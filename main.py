"""64-Maze Blitz solver: exact shortest path (4-directional) per maze.

Strategy: bidirectional breadth-first search over bitsets. Each maze is
packed into one Python int (one bit per cell, one spare wall bit between
rows so horizontal shifts can never wrap into the next row). A BFS layer
is then a handful of C-level bigint shifts/ands instead of a per-cell
Python loop, and expanding the smaller of the two frontiers keeps the
visited area near the meeting point -- a maze whose start or exit sits
in a small walled pocket is decided by exhausting that pocket alone.

Input (grading): the single file in /input, answers to /output/<id>.out.
Local fallback: stdin -> stdout when /input holds nothing.
"""
import os
import sys

# '.' and 'S' and 'E' are open (1), '#' is wall (0).
_TABLE = bytes.maketrans(b".#SE", b"1011")


def solve_one(lines, i):
    """Solve the maze whose 'R C' line is lines[i]; return (answer, next_i)."""
    rc = lines[i].split()
    rows = int(rc[0])
    cols = int(rc[1])
    i += 1
    width = cols + 1  # one spare bit per row: shifts land on it, never wrap
    open_mask = 0
    start_bit = 0
    exit_bit = 0
    for r in range(rows):
        row = lines[i]
        i += 1
        # int(..., 2) puts column 0 at the highest bit; the mirror is
        # consistent across rows, so adjacency is preserved.
        open_mask |= int(row.translate(_TABLE), 2) << (r * width)
        c = row.find(b"S")
        if c >= 0:
            start_bit = 1 << (r * width + (cols - 1 - c))
        c = row.find(b"E")
        if c >= 0:
            exit_bit = 1 << (r * width + (cols - 1 - c))

    front_a = start_bit
    front_b = exit_bit
    seen_a = start_bit
    seen_b = exit_bit
    dist_a = 0
    dist_b = 0
    while True:
        if front_a.bit_count() <= front_b.bit_count():
            dist_a += 1
            front_a = ((front_a << 1) | (front_a >> 1)
                       | (front_a << width) | (front_a >> width)) \
                & open_mask & ~seen_a
            if not front_a:
                return -1, i
            if front_a & seen_b:
                return dist_a + dist_b, i
            seen_a |= front_a
        else:
            dist_b += 1
            front_b = ((front_b << 1) | (front_b >> 1)
                       | (front_b << width) | (front_b >> width)) \
                & open_mask & ~seen_b
            if not front_b:
                return -1, i
            if front_b & seen_a:
                return dist_a + dist_b, i
            seen_b |= front_b


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as f:
            data = f.read()
        stem = name[:-3] if name.endswith(".in") else name
        out_path = "/output/" + stem + ".out"
    else:
        data = sys.stdin.buffer.read()
        out_path = None

    lines = data.split(b"\n")
    total = int(lines[0])
    idx = 1
    answers = []
    for _ in range(total):
        ans, idx = solve_one(lines, idx)
        answers.append(str(ans))
    text = "\n".join(answers) + "\n"
    if out_path is not None:
        with open(out_path, "w") as f:
            f.write(text)
    else:
        sys.stdout.write(text)


main()
