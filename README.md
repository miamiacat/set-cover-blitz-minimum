# Set Cover Blitz: Minimum Subsets in Least CPU

[![make.fun](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/miamiacat/set-cover-blitz-minimum/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/miamiacat/set-cover-blitz-minimum/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

Exact minimum set cover solver in pure Python 3.13 (standard library only, no network), built for the make.fun bounty above: least CPU time wins, answers must be exactly optimal.

## How it works

- Subsets are Python `int` bitmasks (universe up to 40 elements); duplicates, empty and dominated subsets are dropped.
- Impossible instances (an element in no subset) answer `-1` immediately.
- Lower bounds (greedy maximal packing of pairwise-incompatible elements, largest-subset size bound) and a greedy upper bound often meet, settling an instance with no search.
- Otherwise an iterative-deepening decision search proves the optimum: branch on the uncovered element with the fewest covering subsets, try subsets by descending gain, prune with packing/max-gain bounds and a failed-state memo.

## Run

The grader places one batch at `/input/<id>.in` and reads `/output/<id>.out`. Locally, with no `/input` file present, it reads stdin and writes stdout:

```bash
printf '2\n5 4\n3 0 1 2\n2 2 3\n2 3 4\n3 0 2 4\n4 3\n2 0 1\n2 1 2\n1 0\n' | python3 main.py
# 2
# -1
```

Input: `T`, then per instance `U M` and `M` lines `k e1 ... ek`. Output: one line per instance, the minimum number of subsets covering `{0..U-1}`, or `-1`.

## License

MIT — see `LICENSE`.
