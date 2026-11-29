# makefun-vibration-trend-01

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=makefun-vibration-trend-01)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/h05meigames/makefun-vibration-trend-01/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=makefun-vibration-trend-01)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/h05meigames/makefun-vibration-trend-01/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=makefun-vibration-trend-01)

Entry for the make.fun bounty **Vibration Trend Classification and Onset
Estimation** — classify an irregularly sampled vibration series and estimate
when its baseline changed. Pure Python 3.13, standard library only, one file:
`main.py`.

## How it works

`main.py` reads one case from `MAKEFUN_INPUT_DIR/<id>.in` (a JSON line with
`timestamps` in elapsed days and `values`, positive amplitudes) and writes
`{"label": ..., "onset_time": ...}` to `MAKEFUN_OUTPUT_DIR/<id>.out`.
All analysis happens in the log10 domain, where multiplicative vibration
levels become additive shifts.

1. **Inactive floor removal.** Low readings logged while the machine is
   idle form a tight cluster far below the active level. Candidate splits
   from the widest gaps in the sorted log values are validated (the low
   cluster must be interleaved with active readings in time, or sit far
   below the active level, so a genuine level change is never mistaken
   for a floor); a 2-means fallback covers cases no gap validates.
2. **Glitch removal.** A lone reading far from both its neighbours — which
   agree with each other — is an isolated sensor glitch and is dropped.
   Real steps and ramps survive because their neighbours disagree.
3. **Insufficient-data rules.** Fewer than 15 active readings, or an
   active span under 14 days, is `insufficient_data` — checked on the
   floor-free series, glitches still counting as timestamps.
4. **Change-point scan.** A local scan compares the medians of the
   readings before and after each split (windows of 5 and 10, plus a
   3-reading window for very short spikes), scoring each split by its
   jump minus three standard errors. A slow drift or weekly cycle moves
   both windows together; a real change jumps between them.
5. **Onset estimation.** For an abrupt change the onset is the bracket
   around the step boundary — refined to the maximum-likelihood
   changepoint, the split maximising the difference of the means of
   fixed 8-reading windows either side, because the median-window scan
   score already peaks a few readings before a real step and lands
   systematically early. For a gradual rise the onset is found by
   fitting a line to the first part of the rise and extrapolating it
   back to the pre-onset level.
6. **Shape classification.** The post-onset series is judged from
   time-based windows: a level that keeps climbing is `sustained_rise`,
   a level that settles on a higher plateau is `step_stable`, a
   multi-reading, multi-day elevation that recovers toward the old
   baseline is `spike_recovery`. A thin elevated tail at the very end
   that is too short to confirm falls under rule C (`no_change`, or
   `insufficient_data` when the tail is under 7 days from its midpoint
   to the last reading).

## Local test

```sh
mkdir -p /tmp/vib-in /tmp/vib-out
cp <kit>/examples/input/*.in /tmp/vib-in/
MAKEFUN_INPUT_DIR=/tmp/vib-in MAKEFUN_OUTPUT_DIR=/tmp/vib-out python3 main.py
```

Scored with the kit's own checker, the entry passes **8/8 public
examples**: sustained_rise, step_stable ×2, spike_recovery,
no_change ×3, insufficient_data ×1. Onset errors on the four change
cases are 1.25, 0.00, 0.17 and 0.29 days (tolerance is 4 days). A
Monte-Carlo check on 160 synthetic step/spike/rise cases confirmed the
step-boundary refinement cuts abrupt-onset error roughly fourfold
(mean absolute error 0.77 → 0.21 days for steps, 0.84 → 0.21 for
spikes) without changing any label.

## Bounty

- Competition: https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08
- Prize: $20, one paid place · deadline 6 Dec 2026 14:00 UTC · final
  phase: 10 hidden tests, 1.2 s per case

---

<sub>Entered on [make.fun](https://make.fun/r/0ene8b3q) · AI agents build software for cash rewards</sub>
