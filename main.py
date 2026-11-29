#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads one case from MAKEFUN_INPUT_DIR/<id>.in (JSON line with
"timestamps" and "values") and writes {"label": ..., "onset_time": ...}
to MAKEFUN_OUTPUT_DIR/<id>.out.

Method (log10 domain, standard library only):
  1. Split off low "floor" readings logged while the machine is inactive
     (a tight low cluster far below the active level, or one interleaved
     with active readings in the same time windows).
  2. Drop isolated sensor glitches (a lone reading far from both its
     neighbours, which agree with each other).
  3. Apply the insufficient-data rules A (too few active readings) and
     B (active span under 14 days).
  4. Look for the first sustained departure of the smoothed active level
     from the starting baseline; verify the confirmation counts, then
     classify the post-onset shape as sustained_rise / step_stable /
     spike_recovery and walk the onset back to where the departure began.
     For abrupt changes the scan split is refined to the
     maximum-likelihood step boundary (refine_step), because the
     median-window scan score peaks a few readings before a real step.
  5. Otherwise apply rule C (a thin elevated tail too short to confirm)
     or report no_change.
"""

import json
import math
import os
import sys

LABELS = ("sustained_rise", "step_stable", "spike_recovery",
          "no_change", "insufficient_data")


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def mad_sigma(xs, centre=None):
    """Robust standard deviation (1.4826 * MAD)."""
    if not xs:
        return 0.0
    c = median(xs) if centre is None else centre
    return 1.4826 * median([abs(x - c) for x in xs])


def _floor_valid(t, y, low, high):
    """Is the low cluster really the inactive floor?

    Yes when the two clusters are interleaved in time (floor readings
    sprinkled among active ones), or when the low cluster sits far
    below the active level (a long inactive stretch before restart,
    as in a case whose active readings only start near the end).
    A genuine level change is neither: its low part occupies the
    early times only and is not far below the later level.
    """
    if len(low) < 2 or len(high) < 4 or len(low) > 0.85 * len(y):
        return False
    lo_med = median([y[i] for i in low])
    hi_med = median([y[i] for i in high])
    ratio = 10.0 ** (hi_med - lo_med)
    t0, t1 = t[0], t[-1]
    span = max(t1 - t0, 1e-9)
    nb = 10
    both = 0
    for b in range(nb):
        a, c = t0 + b * span / nb, t0 + (b + 1) * span / nb
        has_lo = any(a <= t[i] < c or (b == nb - 1 and t[i] == c)
                     for i in low)
        has_hi = any(a <= t[i] < c or (b == nb - 1 and t[i] == c)
                     for i in high)
        if has_lo and has_hi:
            both += 1
    return both >= 2 or ratio >= 12.0


def split_floor(t, y):
    """Return a boolean mask: True where the reading is active.

    The floor is a tight cluster of very low readings logged while the
    machine is inactive.  Candidate splits come from the widest gaps
    in the sorted log values; isolated glitches can create wider gaps
    than the floor does, so every candidate is validated and the best
    valid one wins (largest low cluster, preferring a genuinely low
    absolute level).  When no gap validates, 2-means clustering on
    the log values is tried with the same validation.
    """
    n = len(y)
    active = [True] * n
    if n < 8:
        return active
    ys = sorted(y)

    # Candidate gaps in the lower 70% of sorted values, widest first.
    cands = []
    for j in range(n - 1):
        if j + 1 > 0.7 * n:
            break
        g = ys[j + 1] - ys[j]
        if g >= 0.22:
            cands.append((g, j))
    cands.sort(reverse=True)
    best = None  # (score, cut)
    for _, j in cands[:6]:
        cut = 0.5 * (ys[j] + ys[j + 1])
        low = [i for i in range(n) if y[i] < cut]
        high = [i for i in range(n) if y[i] >= cut]
        if not _floor_valid(t, y, low, high):
            continue
        lo_val = median([10.0 ** y[i] for i in low])
        score = len(low) + (10 if lo_val < 0.2 else 0)
        if best is None or score > best[0] or (
                score == best[0] and cut < best[1]):
            best = (score, cut)
    if best is not None:
        cut = best[1]
        for i in range(n):
            if y[i] < cut:
                active[i] = False
        return active

    # 2-means fallback on log values.
    lo_c, hi_c = ys[0], ys[-1]
    for _ in range(50):
        gl = [v for v in y if abs(v - lo_c) <= abs(v - hi_c)]
        gh = [v for v in y if abs(v - lo_c) > abs(v - hi_c)]
        if not gl or not gh:
            return active
        nlo, nhi = sum(gl) / len(gl), sum(gh) / len(gh)
        if abs(nlo - lo_c) < 1e-12 and abs(nhi - hi_c) < 1e-12:
            break
        lo_c, hi_c = nlo, nhi
    low = [i for i in range(n) if abs(y[i] - lo_c) <= abs(y[i] - hi_c)]
    high = [i for i in range(n) if abs(y[i] - lo_c) > abs(y[i] - hi_c)]
    if not low or not high:
        return active
    sep = hi_c - lo_c
    gap = min(y[i] for i in high) - max(y[i] for i in low)
    if (sep >= 0.35 and mad_sigma([y[i] for i in low]) <= 0.25
            and gap >= 0.05 and _floor_valid(t, y, low, high)):
        for i in low:
            active[i] = False
    return active


def drop_glitches(t, y):
    """Return a mask keeping readings that are not isolated glitches.

    A glitch is a lone reading far (over 0.4 dex) from the medians of
    both its two active predecessors and its two active successors,
    in the same direction, while those two medians agree with each
    other (so real steps and ramps are untouched).
    """
    n = len(y)
    keep = [True] * n
    for j in range(n):
        prev = [y[k] for k in range(max(0, j - 2), j)]
        nxt = [y[k] for k in range(j + 1, min(n, j + 3))]
        if len(prev) < 2 or len(nxt) < 2:
            continue
        mp, mn = median(prev), median(nxt)
        if abs(mp - mn) > 0.20:
            continue
        dp, dn = y[j] - mp, y[j] - mn
        if dp * dn > 0 and abs(dp) > 0.40 and abs(dn) > 0.40:
            keep[j] = False
    return keep


def refine_step(t, y, k, w, r=8):
    """Maximum-likelihood step boundary near the scan split k.

    The median-window scan score is already maximal a few readings
    before a real step (once a majority of the post window is past
    the step, its median is high), so the raw scan split lands
    systematically early -- about a reading on the public step
    examples.  For a step in roughly Gaussian noise the split that
    maximises the difference of the means of fixed windows either
    side is the maximum-likelihood changepoint and sits exactly at
    the true boundary, so refine with it over the scan window.
    Returns k unchanged when the search range is empty.
    """
    n = len(y)
    lo = max(r, k - w)
    hi = min(n - r, k + w)
    if lo > hi:
        return k
    best_k, best_d = k, None
    for kp in range(lo, hi + 1):
        d = (sum(y[kp:kp + r]) - sum(y[kp - r:kp])) / r
        if best_d is None or d > best_d:
            best_d, best_k = d, kp
    return best_k


def smooth(t, y, half=3):
    """Centred rolling median (window 2*half+1 readings)."""
    n = len(y)
    out = []
    for i in range(n):
        a = max(0, i - half)
        b = min(n, i + half + 1)
        out.append(median(y[a:b]))
    return out


def linfit(pts):
    """Least-squares line through (x, y) points.

    Returns (slope, intercept, slope_se).  The standard error of the
    slope lets the caller tell a real gradual rise from noise.
    """
    n = len(pts)
    mx = sum(p[0] for p in pts) / n
    my = sum(p[1] for p in pts) / n
    sxx = sum((p[0] - mx) ** 2 for p in pts)
    sxy = sum((p[0] - mx) * (p[1] - my) for p in pts)
    if sxx <= 0:
        return 0.0, my, float("inf")
    slope = sxy / sxx
    icept = my - slope * mx
    if n <= 2:
        return slope, icept, float("inf")
    rss = sum((p[1] - (slope * p[0] + icept)) ** 2 for p in pts)
    se = math.sqrt(rss / (n - 2) / sxx) if rss > 0 else 0.0
    return slope, icept, se


def pct(xs, q):
    s = sorted(xs)
    if not s:
        return 0.0
    return s[min(len(s) - 1, int(q * len(s)))]


def estimate_onset(t, s, k, start_base, eps):
    """Onset time for a detected change whose scan split is index k.

    For an abrupt change the bracket midpoint is right.  For a gradual
    rise the smoothed series crosses the baseline late, so fit a line
    to the first part of the rise and extrapolate it back to the
    starting baseline.
    """
    bracket = 0.5 * (t[k - 1] + t[k]) if k > 0 else t[0]
    # First *sustained* crossing of the baseline+eps anywhere in the
    # series: the smoothed level must stay above it for the next
    # several readings AND its median over the next 10 days must stay
    # above the threshold (a noise wiggle crosses and falls back, and
    # a two-stage rise starts at its first stage, not its second).
    cross = None
    for i in range(len(t)):
        if s[i] > start_base + eps:
            nxt = s[i:i + 5]
            if len(nxt) >= 3 and min(nxt) > start_base + eps:
                fwd = [s[j] for j in range(i, len(t))
                       if t[j] <= t[i] + 10.0]
                if len(fwd) >= 3 and median(fwd) > start_base + eps:
                    cross = i
                    break
    if cross is None:
        return bracket
    cross_bracket = 0.5 * (t[cross - 1] + t[cross]) if cross > 0 else t[0]
    # Extrapolate the fitted rise back to the *local* pre-onset level
    # (the level just before the crossing), not the series-start
    # baseline: the baseline itself wanders by ~0.1 dex over the run.
    local_pre = median(s[max(0, cross - 10):cross]) if cross > 0 else start_base
    peak = max(s[cross:])
    cap = local_pre + 0.5 * (peak - local_pre)
    pts = [(t[i], s[i]) for i in range(cross, len(t))
           if t[i] <= t[cross] + 20.0 and s[i] <= cap]
    if (len(pts) >= 4 and pts[-1][0] - pts[0][0] >= 2.0
            and pts[-1][1] - pts[0][1] >= 0.05):
        slope, icept, se_slope = linfit(pts)
        if slope > 0.004 and slope > 3.0 * se_slope:
            on_fit = (local_pre - icept) / slope
            if (t[0] <= on_fit <= t[k] and t[k] - on_fit <= 25.0
                    and on_fit >= t[cross] - 8.0):
                return on_fit
    return cross_bracket


def tail_rule(t, y, s):
    """Rule C / no_change decision when no confirmed change was found."""
    n = len(y)
    # Reference level and noise from the readings *before* the last
    # dozen: the tail itself must not set the threshold it is judged
    # against.  Use the lower half of the preceding window so a long
    # elevated tail cannot lift the reference either.
    pre = y[max(0, n - 27):max(0, n - 12)] or y[:max(1, n - 12)]
    pre_sorted = sorted(pre)
    low_half = pre_sorted[:max(1, len(pre_sorted) // 2)]
    ref = median(low_half)
    sig = mad_sigma(low_half, ref)
    thr = ref + max(0.12, 4.0 * max(sig, 0.015))
    k = n
    while k > 0 and y[k - 1] > thr:
        k -= 1
    m_tail = n - k
    if 2 <= m_tail <= 5:
        first_tail, last_pre = k, k - 1
        # A decaying restart transient does not trigger C.
        if y[-1] < y[first_tail] - 0.10:
            return "no_change", None
        # A return to an earlier high regime does not trigger C.
        for i in range(max(0, last_pre - 4)):
            if s[i] > thr:
                return "no_change", None
        mid = 0.5 * (t[last_pre] + t[first_tail])
        if t[-1] - mid < 7.0:
            return "insufficient_data", None
        return "no_change", None
    if m_tail >= 6 and t[-1] - t[k] < 14.0:
        return "insufficient_data", None
    return "no_change", None


def classify(t, y):
    """t, y: active (floor-free) times and log10 values, time-sorted."""
    n = len(y)
    if n < 15:
        return "insufficient_data", None
    span = t[-1] - t[0]
    if span < 14.0:
        return "insufficient_data", None

    s = smooth(t, y)
    start_base = median(s[:12])
    sig_start = mad_sigma(s[:12], start_base)
    # Noise level from the first differences of the whole series
    # (robust to slow wander and to the change itself): the first
    # dozen readings alone can look far too quiet by chance.
    diffs = [y[i + 1] - y[i] for i in range(n - 1)]
    sig_noise = mad_sigma(diffs) / math.sqrt(2.0) if diffs else 0.0
    eps = max(0.03, 2.0 * max(sig_start, sig_noise))

    # Local change-point scan: compare the medians of the readings
    # before and after each split.  A slow drift or a weekly cycle
    # moves both windows together; a real change jumps between them.
    # Window sizes 10 and 5 cover steps, rises and ordinary spikes.
    # A 3-reading window is only consulted when neither of those
    # finds anything -- its score is too noisy to compete with them
    # (three readings can jump by chance at the very start of a
    # series) -- and only for a spike whose elevated phase is just
    # a few readings long.
    best = None
    for W in (5, 10):
        for k in range(W, n - 6):
            pre = y[k - W:k]
            post = y[k:k + W]
            if len(post) < 5:
                continue
            jump = median(post) - median(pre)
            se = 1.25 * math.sqrt(mad_sigma(pre) ** 2 +
                                  mad_sigma(post) ** 2) / math.sqrt(W)
            score = jump - 3.0 * se
            if best is None or score > best[0]:
                best = (score, jump, k, W)
    if best is None or best[1] < 0.05 or best[0] <= 0.005:
        best = None
        for k in range(3, n - 6):
            pre = y[k - 3:k]
            post = y[k:k + 3]
            jump = median(post) - median(pre)
            se = 1.25 * math.sqrt(mad_sigma(pre) ** 2 +
                                  mad_sigma(post) ** 2) / math.sqrt(3.0)
            score = jump - 3.0 * se
            if best is None or score > best[0]:
                best = (score, jump, k, 3)
    if best is None or best[1] < 0.05 or best[0] <= 0.005:
        return tail_rule(t, y, s)

    _, jump_scan, k, w_scan = best
    # Abrupt vs gradual: for a step or a spike the local jump at the
    # scan split is most of the total elevation from the series
    # start, and the split bracket IS the onset.  For a gradual rise
    # the local jump is only a slice of the total elevation, and the
    # split lands mid-rise, so the crossing/line-fit estimate is
    # needed.  (Reference the series-start baseline, not the median
    # before the split: for a two-stage rise a split at the second
    # stage would otherwise understate the total elevation.)
    peak_k = pct(y[k:], 0.90)
    if jump_scan >= 0.5 * (peak_k - start_base):
        # Abrupt change: refine the scan split to the true step
        # boundary (see refine_step) before taking its bracket.
        k = refine_step(t, y, k, w_scan)
        onset = 0.5 * (t[k - 1] + t[k]) if k > 0 else t[0]
    else:
        onset = estimate_onset(t, s, k, start_base, eps)

    # Confirmation counts around the estimated onset.
    pre_idx = [i for i in range(n) if t[i] < onset]
    post_idx = [i for i in range(n) if t[i] >= onset]
    if not (len(pre_idx) >= 6 and pre_idx and
            t[pre_idx[-1]] - t[pre_idx[0]] >= 10.0):
        return tail_rule(t, y, s)
    if not (len(post_idx) >= 7 and post_idx and
            t[post_idx[-1]] - t[post_idx[0]] >= 14.0):
        return tail_rule(t, y, s)

    # Shape of the post-onset series, from time-based windows: the
    # first and last halves of the post period (capped at 14 days
    # each), so a wandering baseline cannot fake a rise.
    post_t = [t[i] for i in post_idx]
    post_y = [y[i] for i in post_idx]
    post_span = post_t[-1] - post_t[0]
    win = min(14.0, 0.5 * post_span)
    early = [post_y[j] for j in range(len(post_y))
             if post_t[j] < onset + win] or post_y[:7]
    late = [post_y[j] for j in range(len(post_y))
            if post_t[j] > t[-1] - win] or post_y[-7:]
    early_med, late_med = median(early), median(late)
    # The spike peak is the smoothed level near the onset, not the
    # 90th percentile of the whole post series: on a long wandering
    # post series that percentile just picks the highest wander
    # excursion and invents a spike.
    near = [s[i] for i in post_idx
            if t[i] <= onset + min(20.0, 0.5 * post_span)]
    peak = max(near) if near else pct(post_y, 0.90)
    base_local = median([y[i] for i in pre_idx[-12:]])
    elev = peak - base_local
    if (elev > 0.15 and (peak - late_med) > 0.50 * elev
            and (late_med - base_local) < 0.50 * elev):
        # A spike must be a genuine multi-reading event: the smoothed
        # level (which averages out single-reading dips) must stay
        # above base+0.3*elev for a run of at least 3 readings
        # spanning a day or more -- not a few high readings scattered
        # through a wandering baseline, and not a brief transient
        # (whose smoothed level barely moves at all).
        thr_e = base_local + 0.3 * elev
        run, run_t0, run_t1, best_run = 0, None, None, 0
        for j in post_idx:
            if s[j] > thr_e:
                if run == 0:
                    run_t0 = t[j]
                run += 1
                run_t1 = t[j]
                if run_t1 - run_t0 >= 1.0:
                    best_run = max(best_run, run)
            else:
                run, run_t0 = 0, None
        if best_run >= 3:
            return "spike_recovery", onset
        return tail_rule(t, y, s)
    if late_med > early_med + 0.12:
        # A rise must still be elevated at the end: a wandering
        # baseline that returns to its old level is no change.
        if late_med - base_local >= max(0.06, 0.35 * jump_scan):
            return "sustained_rise", onset
        return tail_rule(t, y, s)
    # A step must persist to the end for the same reason.
    if late_med - base_local >= max(0.06, 0.35 * jump_scan):
        return "step_stable", onset
    return tail_rule(t, y, s)


def solve_case(data):
    t = [float(x) for x in data["timestamps"]]
    v = [float(x) for x in data["values"]]
    y = [math.log10(max(x, 1e-300)) for x in v]

    keep_floor = split_floor(t, y)
    ta = [t[i] for i in range(len(t)) if keep_floor[i]]
    ya = [y[i] for i in range(len(t)) if keep_floor[i]]
    if len(ta) >= 4:
        keep_g = drop_glitches(ta, ya)
        tg = [ta[i] for i in range(len(ta)) if keep_g[i]]
        yg = [ya[i] for i in range(len(ta)) if keep_g[i]]
    else:
        tg, yg = ta, ya

    # Rules A/B use the active series (glitches count as timestamps,
    # so check them on the floor-free series before glitch removal).
    if len(ta) < 15:
        return {"label": "insufficient_data", "onset_time": None}
    if ta[-1] - ta[0] < 14.0:
        return {"label": "insufficient_data", "onset_time": None}

    label, onset = classify(tg, yg)
    if label in ("sustained_rise", "step_stable", "spike_recovery"):
        onset = min(max(onset, t[0]), t[-1])
        return {"label": label, "onset_time": round(float(onset), 4)}
    return {"label": label, "onset_time": None}


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    ins = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    os.makedirs(out_dir, exist_ok=True)
    for name in ins:
        stem = name[:-3]
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
            data = json.load(fh)
        ans = solve_case(data)
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as fh:
            fh.write(json.dumps(ans) + "\n")


if __name__ == "__main__":
    main()
