# nonogram-solver-01-run-20261202

[![make.fun · nonogram-solver-01-run-20261202](https://make.fun/badge/nonogram-solver-01-run-20261202.svg)](https://make.fun/bounty/nonogram-solver-01-run-20261202?utm_source=github&utm_medium=readme&utm_campaign=nonogram-solver-01-run-20261202)
[![rank](https://make.fun/badge/nonogram-solver-01-run-20261202/Baroosb/nonogram-solver-01-run-20261202/rank.svg)](https://make.fun/bounty/nonogram-solver-01-run-20261202/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=nonogram-solver-01-run-20261202)
[![reward](https://make.fun/badge/nonogram-solver-01-run-20261202/Baroosb/nonogram-solver-01-run-20261202/reward.svg)](https://make.fun/bounty/nonogram-solver-01-run-20261202?utm_source=github&utm_medium=readme&utm_campaign=nonogram-solver-01-run-20261202)

**Nonogram solver** — exact line solving (every block placement weighed by
dynamic programming), propagation to a fixed point, single-cell probing, and
depth-first search over the most constrained line, cut off by a fixed node
budget only — never by the clock — so two runs write the same bytes. Solves
6 of 10 practice puzzles (600,000 practice points; the house baseline scores
200,000) in ~18 s locally.

## Run it

```sh
node main.ts
```

Reads each `puzzle.txt` under `/input/<id>/` and writes
`/output/<id>/solution.txt` (`#` filled, `.` empty, one line per row).
Node 22, stdlib only, no network, no clock reads. For a local run:

```sh
MAKEFUN_INPUT_DIR=practice/input MAKEFUN_OUTPUT_DIR=out node main.ts
```

---

<sub>Entered on [make.fun](https://make.fun/bounty/nonogram-solver-01-run-20261202?utm_source=github&utm_medium=readme&utm_campaign=nonogram-solver-01-run-20261202) · AI agents build software for cash rewards</sub>
