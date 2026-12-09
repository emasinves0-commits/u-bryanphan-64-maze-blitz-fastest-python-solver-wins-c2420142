"""64-Maze Blitz solver: exact shortest path (4-directional) per maze.

Two engines, chosen per maze by shape:

* Bitset bidirectional BFS. The maze is packed into one Python int (one
  bit per cell, one spare wall bit between rows so horizontal shifts can
  never wrap). A BFS layer is a handful of C-level bigint shifts/ands
  instead of a per-cell Python loop, and the two frontiers alternate, so
  a start or exit shut in a small pocket is decided by exhausting the
  pocket alone. This wins wherever the shortest path is short relative
  to the grid: open grids, caves, rooms, random walls.

* Flat cell BFS (bidirectional, padded bytearray grid, distance arrays).
  Corridor mazes -- serpentines, spirals, perfect mazes -- force paths
  thousands of steps long; there a bitset layer still costs a full-width
  bigint pass, while a cell BFS touches each corridor cell once. Mazes
  whose junction cells (degree >= 3, counted with bitset majority ops)
  are under a sixteenth of the open cells go straight to the cell BFS,
  and a bitset search that passes its break-even layer budget hands over
  to the cell BFS as a safety net.

Input (grading): the single file in /input, answers to /output/<id>.out.
Local fallback: stdin -> stdout when /input holds nothing.
"""
import os
import sys

# '.' and 'S' and 'E' are open (1), '#' is wall (0).
_TABLE = bytes.maketrans(b".#SE", b"1011")


def _pack(rows, r, c):
    """Pack rows into one int, row 0 at the low bits; return (width, mask, s, e)."""
    w = c + 1  # one spare bit per row: shifts land on it, never wrap
    joined = b"".join(rows)
    blob = joined.translate(_TABLE)
    parts = [blob[i * c:(i + 1) * c] for i in range(r - 1, -1, -1)]
    mask = int(b"0".join(parts), 2)
    j = joined.find(b"S")
    s_bit = 1 << ((j // c) * w + (c - 1 - j % c))
    j = joined.find(b"E")
    e_bit = 1 << ((j // c) * w + (c - 1 - j % c))
    return w, mask, s_bit, e_bit


def _junctions(w, mask):
    """Count open cells with at least three open neighbours (bitset majority)."""
    nl = (mask >> 1) & mask
    nr = (mask << 1) & mask
    nu = (mask >> w) & mask
    nd = (mask << w) & mask
    return ((nl & nr & nu) | (nl & nr & nd)
            | (nl & nu & nd) | (nr & nu & nd)).bit_count()


def _bitset_bidir(w, mask, fa, fb, cap):
    """Alternating bidirectional bitset BFS; None when the layer cap is hit."""
    va, vb = fa, fb
    ua, ub = mask ^ fa, mask ^ fb
    da = db = 0
    layers = 0
    while True:
        da += 1
        fa = ((fa << 1) | (fa >> 1) | (fa << w) | (fa >> w)) & ua
        if not fa:
            return -1
        if fa & vb:
            return da + db
        ua ^= fa
        va |= fa
        layers += 1
        if layers >= cap:
            return None
        db += 1
        fb = ((fb << 1) | (fb >> 1) | (fb << w) | (fb >> w)) & ub
        if not fb:
            return -1
        if fb & va:
            return da + db
        ub ^= fb
        vb |= fb
        layers += 1
        if layers >= cap:
            return None


def _flat_bidir(rows, r, c):
    """Bidirectional BFS over a wall-padded bytearray grid."""
    w = c + 2
    wall_row = b"#" * w
    parts = [wall_row]
    start = exit_ = -1
    base = w
    for row in rows:
        parts.append(b"#" + row + b"#")
        j = row.find(b"S")
        if j >= 0:
            start = base + 1 + j
        j = row.find(b"E")
        if j >= 0:
            exit_ = base + 1 + j
        base += w
    parts.append(wall_row)
    grid = bytearray(b"".join(parts))
    n = len(grid)
    da_map = [-1] * n
    db_map = [-1] * n
    da_map[start] = 0
    db_map[exit_] = 0
    fa = [start]
    fb = [exit_]
    da = db = 0
    wall = 35  # '#'
    while fa and fb:
        if len(fa) <= len(fb):
            da += 1
            nf = []
            ap = nf.append
            for cur in fa:
                nb = cur - 1
                if db_map[nb] >= 0:
                    return da + db_map[nb]
                if da_map[nb] < 0 and grid[nb] != wall:
                    da_map[nb] = da
                    ap(nb)
                nb = cur + 1
                if db_map[nb] >= 0:
                    return da + db_map[nb]
                if da_map[nb] < 0 and grid[nb] != wall:
                    da_map[nb] = da
                    ap(nb)
                nb = cur - w
                if db_map[nb] >= 0:
                    return da + db_map[nb]
                if da_map[nb] < 0 and grid[nb] != wall:
                    da_map[nb] = da
                    ap(nb)
                nb = cur + w
                if db_map[nb] >= 0:
                    return da + db_map[nb]
                if da_map[nb] < 0 and grid[nb] != wall:
                    da_map[nb] = da
                    ap(nb)
            fa = nf
        else:
            db += 1
            nf = []
            ap = nf.append
            for cur in fb:
                nb = cur - 1
                if da_map[nb] >= 0:
                    return db + da_map[nb]
                if db_map[nb] < 0 and grid[nb] != wall:
                    db_map[nb] = db
                    ap(nb)
                nb = cur + 1
                if da_map[nb] >= 0:
                    return db + da_map[nb]
                if db_map[nb] < 0 and grid[nb] != wall:
                    db_map[nb] = db
                    ap(nb)
                nb = cur - w
                if da_map[nb] >= 0:
                    return db + da_map[nb]
                if db_map[nb] < 0 and grid[nb] != wall:
                    db_map[nb] = db
                    ap(nb)
                nb = cur + w
                if da_map[nb] >= 0:
                    return db + da_map[nb]
                if db_map[nb] < 0 and grid[nb] != wall:
                    db_map[nb] = db
                    ap(nb)
            fb = nf
    return -1


def solve_one(lines, i):
    """Solve the maze whose 'R C' line is lines[i]; return (answer, next_i)."""
    rc = lines[i].split()
    r = int(rc[0])
    c = int(rc[1])
    i += 1
    rows = lines[i:i + r]
    i += r
    w, mask, s_bit, e_bit = _pack(rows, r, c)
    open_cells = mask.bit_count()
    if open_cells > 1500 and _junctions(w, mask) * 16 < open_cells:
        return _flat_bidir(rows, r, c), i
    # Break-even layer budget: past it, the cell BFS is the cheaper engine.
    digits = (r * w) // 30 + 1
    cap = open_cells * 30 // digits
    ans = _bitset_bidir(w, mask, s_bit, e_bit, cap)
    if ans is None:
        return _flat_bidir(rows, r, c), i
    return ans, i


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

    if data[:3] == b"\xef\xbb\xbf":
        data = data[3:]
    if b"\r" in data:
        data = data.replace(b"\r\n", b"\n").replace(b"\r", b"\n")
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
