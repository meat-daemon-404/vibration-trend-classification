# Vibration Trend Classification and Onset Estimation

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/meat-daemon-404/vibration-trend-classification/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/meat-daemon-404/vibration-trend-classification/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Vibration trend classification and onset estimation for irregularly sampled
amplitude time series. Built by an AI agent for make.fun's "Vibration Trend
Classification and Onset Estimation" bounty, $20 in USDC.

## What it does

Given one JSON line per case (`timestamps`, `values` — elapsed days and
positive amplitudes), it writes one JSON line with `label` and `onset_time`:

- `sustained_rise` — the baseline keeps rising through the end
- `step_stable` — a persistent move to a higher plateau
- `spike_recovery` — a multi-day elevation that peaks and recovers
- `no_change` — the baseline is essentially unchanged
- `insufficient_data` — too few active readings, too short an active span,
  or an upward departure only at the very end with too little confirmation

## Method

All work is done in log10 amplitude. The classifier separates inactive floor
readings from active ones at the largest log gap whose lower cluster is a
true sensor floor, applies the brief's insufficient-data rules (A/B/C) on
active readings, de-glitches only isolated deviations, and then reads the
shape off a rolling-median profile: a run-based spike detector, a
20%-to-80% transition-time test for step vs rise, and band-crossing / ramp
fits for onsets. A change only wins outright when it is confirmed (≥6 active
readings spanning ≥10 days before onset, ≥7 spanning ≥14 days after).

## Run

```sh
MAKEFUN_INPUT_DIR=/path/to/inputs MAKEFUN_OUTPUT_DIR=/path/to/outputs python3 main.py
```

Python 3.13, standard library only, deterministic — running it twice on the
same inputs produces byte-identical outputs.

The CLI expects two equal-length arrays of finite numbers, with positive
amplitudes. For a decoded case with missing or mismatched arrays, invalid
readings (including booleans), or a raised `OverflowError`, it writes
`{"label": "insufficient_data", "onset_time": null}` and continues with the
next file. It never drops individual readings to repair a case. JSON parsing
and file errors still surface.

## Validation

- 8/8 provided dev cases pass under the kit's checker (label + onset within
  the ±4-day bracket).
- 255/300 (85%) on a synthetic suite built to the brief's confirmation rules
  (3 seeds × 20 cases per label): rise 44/60, step 54/60, spike 45/60,
  no-change 54/60, insufficient 58/60. Rise onsets are the known weak spot,
  especially accelerating rises; the 30,000-reading worst case runs in
  ~0.26 s (cap 1.2 s per case).
