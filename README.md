# Vibration Trend Classification and Onset Estimation

Entry for the make.fun competition "Vibration Trend Classification and
Onset Estimation" (u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08).

`main.py` (Python 3.13, standard library only) reads one JSON line per
`.in` file in `MAKEFUN_INPUT_DIR` (default `/input`) holding
`timestamps` (elapsed days) and `values` (positive amplitudes), and
writes one JSON line to the matching `.out` file in
`MAKEFUN_OUTPUT_DIR` (default `/output`) with `label` (one of
`sustained_rise`, `step_stable`, `spike_recovery`, `no_change`,
`insufficient_data`) and `onset_time` (a number for a change, else
null).

Method, all in log-amplitude space with medians throughout:

- Split off low inactive floor readings when the value distribution is
  clearly bimodal; mark isolated glitches (a reading far from both
  neighbours while the neighbours agree).
- Apply insufficient-data rules A (fewer than 15 active readings) and
  B (active span under 14 days), counting glitches as the rules state.
- Detect a confirmed change on equal-count bin medians by scanning
  changepoints for constant-to-constant (step), constant-to-linear
  (sustained rise) and constant-to-constant-to-constant with recovery
  (spike) models, under the confirmed-change support requirements.
  A brief decaying elevation that starts at its peak right after a
  long gap is treated as a restart transient, not a spike.
- Refine the onset at reading level as the first sustained exit of a
  time-limited rolling median from the baseline band, walking back
  over ramps (step) or a strictly increasing smoothed departure
  (rise), with a bounded linear-intersection correction for slow
  rises.
- If no confirmed change exists, apply rule C (a clear departure only
  at the very end with 2 to 5 elevated readings and a tail span under
  7 days on the full active timestamps), excluding restart
  transients, returns to an earlier high regime and lone glitches.

Deterministic: no randomness, no clock, no network. Handles uneven
sampling, gaps, inactive floor periods, daily/weekly cycles, heavy
tails and correlated noise.

[![make.fun bounty](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/adzinsyariif/vibration-trend-classification/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/adzinsyariif/vibration-trend-classification/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
