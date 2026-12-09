# 64-Maze Blitz — Fastest Python Solver

[![make.fun](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![rank](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/emasinves0-commits/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/rank.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![reward](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/emasinves0-commits/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/reward.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)

Exact shortest-path solver for batches of up to 64 grid mazes (4-directional
steps from `S` to `E`, or `-1` when unreachable), written for the make.fun
bounty above. Python 3.13, standard library only.

## Approach

Each maze is packed into a single Python integer — one bit per cell, with
one spare wall bit between rows so a horizontal shift can never wrap into
the neighbouring row. Shortest paths are found with a **bidirectional
breadth-first search over bitsets**: one BFS layer is a few C-level bigint
shifts and masks rather than a per-cell Python loop, and the smaller of the
two frontiers is expanded each step. That keeps the visited area close to
the meeting point on open grids, halves the layer count on long corridors,
and decides pocket-unreachable mazes by exhausting the small pocket alone.

Parsing stays at C speed too: rows are translated to `0`/`1` bytes and read
with `int(..., 2)`, and `S`/`E` are located with `bytes.find`.

## Run

In grading the program reads the single file in `/input` and writes answers
to `/output/<id>.out`. For a local check it falls back to stdin/stdout:

```sh
python3 main.py < sample.txt
```

Output is one line per maze: the fewest steps, or `-1`.
