# Vibration Trend Classification and Onset Estimation

Entry for the make.fun competition "Vibration Trend Classification and Onset Estimation" (u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08).

`main.py` (Python 3.13, standard library only) reads one JSON line per `.in` file in `MAKEFUN_INPUT_DIR` (default `/input`) holding `timestamps` and `values`, and writes one JSON line to the matching `.out` file in `MAKEFUN_OUTPUT_DIR` (default `/output`) with `label` (`sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, `insufficient_data`) and `onset_time`.

In log space with medians: split inactive floor readings, drop isolated glitches, apply rules A/B, scan bin medians for step/rise/spike changes under the confirmed-change support rules (a decaying post-gap peak is a restart transient), refine onset from a rolling-median band exit, then apply rule C, else `no_change`. Deterministic, no network.

[![make.fun bounty](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/adzinsyariif/vibration-trend-classification/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/adzinsyariif/vibration-trend-classification/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
