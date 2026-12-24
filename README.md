# Exact Set Cover Benchmark (Python)

[![make.fun](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/cryptocollectorid/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/leaderboard)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/cryptocollectorid/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Exact minimum set cover for batches of instances (U ≤ 40, M ≤ 64),
by themitecho. Pure Python 3 standard library, no network.

## Approach

- Subsets are Python-int bitmasks; duplicates, empty and dominated
  subsets are dropped.
- Upper bound from the greedy cover; lower bounds from a greedy
  packing (elements no two of which share a subset) and from
  fractional packing weights: element weights with every subset's
  weight sum at most 1, fitted by eight multiplicative-weights
  iterations, close to the LP bound.
- Iterative deepening from the lower bound: a decision search for a
  cover of k subsets branches on the uncovered element with the
  fewest allowed subsets, taking one branch subset and forbidding
  the ones tried before it so no cover is explored twice. Elements
  with a single allowed subset force it. Pruning by uncovered
  weight, two packing bounds, and a minimum subset-weight threshold
  for the current k.

## Run

The grader mounts one input file: the program reads
`$MAKEFUN_INPUT_DIR/<id>.in` (default `/input`) and writes
`$MAKEFUN_OUTPUT_DIR/<id>.out` (default `/output`). With no input
file present it falls back to stdin/stdout for local testing:

```
python3 main.py < input
```

Input: `T`, then per instance `U M` followed by M lines
`k e1 ... ek`. Output: one line per instance, the minimum number of
subsets covering `{0..U-1}`, or `-1` if impossible.
