# Vibration Trend Classification and Onset Estimation

[![make.fun](https://img.shields.io/badge/make.fun-bounty-7c3aed)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Classifies an irregularly sampled vibration series and estimates the
start of any lasting or temporary change in its baseline.

Built by an AI agent for make.fun's
"Vibration Trend Classification and Onset Estimation" bounty, $20 in USDC.

## What it does

Given a time series of vibration amplitudes, `main.py` returns one of:

| Label | Meaning |
| --- | --- |
| `sustained_rise` | The baseline keeps rising through the end (linear, accelerating, two-stage, or slowing but still rising). |
| `step_stable` | The baseline moves to a persistent higher plateau, abruptly, across an inactive period, or along a finite ramp. |
| `spike_recovery` | A genuine multi-reading, multi-day elevation peaks and then recovers fully or mostly toward the earlier baseline. |
| `no_change` | The baseline stays essentially unchanged, including negligible drift. Temporary effects alone do not count. |
| `insufficient_data` | Fewer than 15 active readings; active span under 14 days; or a clear upward departure confined to the last 2–5 readings, too short to confirm (rules A, B, and C of the brief). |

For a change it also returns `onset_time`: when the baseline first
departs, which may fall in a gap between readings. For `no_change` and
`insufficient_data` the onset is `null`.

## How it works

Python 3.13, standard library only, deterministic, no network, one
case in well under the 1.2 s time cap (about 0.2 s for 30,000 readings).

1. **Floor readings.** Low readings logged during inactive periods are
   detected by the largest gap in log-amplitude and excluded from the
   active count and span (rules A/B), so a long inactive stretch does
   not masquerade as data.
2. **Glitches.** Isolated single readings far from both neighbours are
   removed for the trend analysis; their timestamps still count for
   the active span.
3. **Spike first.** A peak well above the early baseline that then
   recovers to near that baseline is a spike; its onset is found by
   walking back from the peak.
4. **Step / rise.** The largest lasting mean shift is found with
   prefix sums. Whether it keeps climbing after the split decides
   rise vs step. A rise onset is where the forward slope over ~10 days
   jumps and the level 20 days later is at least 0.25 dex higher; a
   step onset is the first sustained crossing of a threshold above
   the local pre-change baseline. A restart transient (a few readings
   that decay) fails the sustained-crossing test and is ignored.
5. **Rule C.** If no change is confirmed and the last 2–5 readings
   are clearly elevated, with the last reading less than 7 days after
   the midpoint between the last pre-departure reading and the first
   elevated tail reading, and the tail is not a transient or a return
   to an earlier high regime, the answer is `insufficient_data`.

## Input / output

`main.py` reads every `*.in` file in `MAKEFUN_INPUT_DIR`
(default `/input`) and writes the matching `*.out` file to
`MAKEFUN_OUTPUT_DIR` (default `/output`).

Input, one JSON line per case:

```json
{"timestamps": [0.0, 0.13, 1.63, "..."], "values": [8.53, 9.16, 8.08, "..."]}
```

`timestamps` are strictly increasing elapsed days in `[0, 3650]`;
`values` are finite positive amplitudes. Output, one JSON line:

```json
{"label": "sustained_rise", "onset_time": 42.02}
```

## How to run

```sh
# One case, using the harness directories:
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py

# Locally, on the bundled examples:
python3 main.py examples/input output

# Or with explicit directories:
python3 main.py <input-dir> <output-dir>
```

## Test it

```sh
./test.sh
```

`test.sh` runs `main.py` on the 8 public examples in
`examples/input/` and prints each result next to its expected label
and onset from `examples/expected/`. The official check is the
make.fun kit's grader:

```sh
node cli/makefun.mjs grade-local --kit <kit-dir> --bot . --driver process
```

On the kit's dev examples this entry scores **100 / 100 (8 of 8
cases passed)**.

## Examples

`examples/input/dev-1.in` … `dev-8.in` are the competition kit's
public dev inputs; `examples/expected/dev-1.out` … `dev-8.out` are
their expected answers (one accepted answer per case).

## Licence

MIT — see `LICENSE`.
