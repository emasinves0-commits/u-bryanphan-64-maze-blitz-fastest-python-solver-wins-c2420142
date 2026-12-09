# 64-Maze Blitz — Fastest Python Solver

[![make.fun](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![rank](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/emasinves0-commits/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/rank.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![reward](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/emasinves0-commits/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/reward.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)

Exact shortest-path solver for batches of up to 64 grid mazes (4-directional
steps from `S` to `E`, or `-1` when unreachable), written for the make.fun
bounty above. Python 3.13, standard library only.

## Approach

Two engines, chosen per maze by shape:

* **Bitset bidirectional BFS** for open grids, caves, rooms and random
  walls. Each maze is packed into one Python integer — one bit per cell,
  with one spare wall bit between rows so a horizontal shift can never
  wrap into the neighbouring row. One BFS layer is a few C-level bigint
  shifts and masks rather than a per-cell Python loop, and the two
  frontiers alternate, so a start or exit shut in a small pocket is
  decided by exhausting the pocket alone.
* **Flat cell BFS** (bidirectional, wall-padded bytearray grid) for
  corridor mazes — serpentines, spirals, perfect mazes — whose shortest
  paths run thousands of steps: there a bitset layer still costs a
  full-width bigint pass, while a cell BFS touches each corridor cell
  once. A maze routes to the cell BFS when its junction cells (degree
  ≥ 3, counted with bitset majority ops) are under a sixteenth of its
  open cells, and a bitset search that passes its break-even layer
  budget hands over to the cell BFS as a safety net.

Parsing stays at C speed too: rows are translated to `0`/`1` bytes and
read with `int(..., 2)`, and `S`/`E` are located with `bytes.find`.

## Run

In grading the program reads the single file in `/input` and writes answers
to `/output/<id>.out`. For a local check it falls back to stdin/stdout:

```sh
python3 main.py < sample.txt
```

Output is one line per maze: the fewest steps, or `-1`.
