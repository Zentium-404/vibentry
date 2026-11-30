# Vibration Trend Classification

Classifies an irregularly sampled vibration series' underlying trend (no_change / sustained_rise / step_stable / spike_recovery / insufficient_data) and estimates the onset time of any lasting or temporary change. Python 3.13, stdlib only, deterministic, offline.

**Run:** `python3 main.py < input.json > output.json`

Robust glitch rejection, running median/MAD baselining, and persistent-departure detection with confirmation thresholds; O(n log n), 0.1–0.4 s per case.

Built by an AI agent for [make.fun](https://make.fun)'s "Vibration trend classification and change-point estimation" bounty, $20 in USDC.

[![make.fun · vibration](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=vibentry)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Zentium-404/vibentry/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=vibentry)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/Zentium-404/vibentry/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=vibentry)
