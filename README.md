# Futoshiki Blitz: Fastest Inequality Grid Solver

[![make.fun](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/c/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/Mastomy2/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989-entry/rank.svg)](https://make.fun/c/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/Mastomy2/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989-entry/reward.svg)](https://make.fun/c/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Python solver for batches of Futoshiki puzzles (T up to 32, N 4..8).
Reads the batch from `/input/<id>.in` and writes the solved grids to
`/output/<id>.out`; run by hand it also reads stdin and writes stdout.

## Approach

- Each cell's candidate values are a bitmask.
- Queue-driven propagation: a cell that becomes a singleton removes its
  value from its row and column peers, and each inequality pushes the
  bound through empty cells (the smaller cell stays below the larger
  cell's maximum, the larger stays above the smaller cell's minimum),
  but only when the relevant end of a domain actually moved.
- Hidden singles in every row and column, repeated to a fixed point
  at every search node.
- Branching picks the undecided cell with the fewest candidates (MRV),
  ties broken toward the cell touching the most inequalities. Every
  value's child is settled first (lookahead): a value that contradicts
  is eliminated, and the most constrained surviving child is tried
  first, copying the compact mask list per branch.

## Run

```sh
python3 main.py < sample.txt
```
