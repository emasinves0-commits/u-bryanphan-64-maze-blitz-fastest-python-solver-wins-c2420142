"""64-Maze Blitz solver: exact shortest path (4-directional) per maze.

Engines: extent-balanced bitset bidirectional BFS (four layers per
step, rows flipped toward the low bits, periodic re-pricing against
the cell BFS with hand-over), flat bidirectional cell BFS for
hand-overs, and unidirectional cell BFS for corridor mazes (junction
cells under a tenth of open cells, counted with bitset majority ops).
Input: the single file in /input -> /output/<id>.out; stdin fallback.
"""
import os
import sys

_TABLE = bytes.maketrans(b".#SE", b"1011")
_DTABLE = bytes(bytearray(b"\x00" * 35 + b"\x01" + b"\x00" * 220))


def _bitset_bidir(w, mask, fa, fb, cap, manhattan, open_cells, limbs):
    ua = mask ^ fa
    ub = mask ^ fb
    da = db = 0
    safe = manhattan - 1
    run = 0
    last = 0
    fa_bl = fa.bit_length()
    fb_bl = fb.bit_length()
    layers = 0
    next_check = 16
    v_oldest = 0
    v_older = 0
    v_newer = 0
    while True:
        side = 0 if fa_bl <= fb_bl else 1
        if run >= 99:
            side = 1 - last
        if side != last:
            run = 0
        last = side
        run += 1
        if side == 0:
            da += 4
            f1 = ((fa << 1) | (fa >> 1) | (fa << w) | (fa >> w)) & ua
            f2 = ((f1 << 1) | (f1 >> 1) | (f1 << w) | (f1 >> w)) & ua
            f3 = ((f2 << 1) | (f2 >> 1) | (f2 << w) | (f2 >> w)) & ua
            fa = ((f3 << 1) | (f3 >> 1) | (f3 << w) | (f3 >> w)) & ua
            comb = f1 | f2 | f3 | fa
            if da + db > safe and comb & ub < comb:
                c2 = f1 | f2
                if c2 & ub < c2:
                    return da + db - 3 if f1 & ub < f1 else da + db - 2
                return da + db - 1 if f3 & ub < f3 else da + db
            if not fa:
                return -1
            ua ^= comb
            fa_bl = fa.bit_length()
        else:
            db += 4
            f1 = ((fb << 1) | (fb >> 1) | (fb << w) | (fb >> w)) & ub
            f2 = ((f1 << 1) | (f1 >> 1) | (f1 << w) | (f1 >> w)) & ub
            f3 = ((f2 << 1) | (f2 >> 1) | (f2 << w) | (f2 >> w)) & ub
            fb = ((f3 << 1) | (f3 >> 1) | (f3 << w) | (f3 >> w)) & ub
            comb = f1 | f2 | f3 | fb
            if da + db > safe and comb & ua < comb:
                c2 = f1 | f2
                if c2 & ua < c2:
                    return da + db - 3 if f1 & ua < f1 else da + db - 2
                return da + db - 1 if f3 & ua < f3 else da + db
            if not fb:
                return -1
            ub ^= comb
            fb_bl = fb.bit_length()
        layers += 4
        if layers == next_check:
            if layers >= cap:
                return None
            visited = 2 * open_cells - ua.bit_count() - ub.bit_count()
            if layers >= 48:
                growth = visited - v_older
                if growth > 0 and visited > 0:
                    remaining = (open_cells - visited) * 32 // growth
                    if growth * 4 > (v_older - v_oldest) * 5:
                        remaining //= 2
                    flat_visited = visited * (layers + remaining) // layers
                    if flat_visited > open_cells:
                        flat_visited = open_cells
                    if remaining * limbs * 6 > flat_visited * 300:
                        return None
            v_oldest = v_older
            v_older = v_newer
            v_newer = visited
            next_check = layers + 16
        elif layers >= cap:
            return None


def _flat_grid(rows, r, c):
    w = c + 2
    wall_row = b"#" * w
    grid = wall_row + b"#" + b"##".join(rows) + b"#" + wall_row
    return w, grid, list(grid.translate(_DTABLE))


def _flat_bidir(rows, r, c):
    w, grid, d = _flat_grid(rows, r, c)
    start = grid.find(b"S")
    exit_ = grid.find(b"E")
    d[start] = 2
    d[exit_] = -2
    fa = [start]
    fb = [exit_]
    da = db = 0
    while fa and fb:
        if len(fa) <= len(fb):
            da += 1
            nv = da + 2
            nf = []
            ap = nf.append
            for cur in fa:
                nb = cur - 1
                v = d[nb]
                if not v:
                    d[nb] = nv
                    ap(nb)
                elif v < 0:
                    return da - v - 2
                nb = cur + 1
                v = d[nb]
                if not v:
                    d[nb] = nv
                    ap(nb)
                elif v < 0:
                    return da - v - 2
                nb = cur - w
                v = d[nb]
                if not v:
                    d[nb] = nv
                    ap(nb)
                elif v < 0:
                    return da - v - 2
                nb = cur + w
                v = d[nb]
                if not v:
                    d[nb] = nv
                    ap(nb)
                elif v < 0:
                    return da - v - 2
            fa = nf
        else:
            db += 1
            nv = -db - 2
            nf = []
            ap = nf.append
            for cur in fb:
                nb = cur - 1
                v = d[nb]
                if not v:
                    d[nb] = nv
                    ap(nb)
                elif v > 1:
                    return db + v - 2
                nb = cur + 1
                v = d[nb]
                if not v:
                    d[nb] = nv
                    ap(nb)
                elif v > 1:
                    return db + v - 2
                nb = cur - w
                v = d[nb]
                if not v:
                    d[nb] = nv
                    ap(nb)
                elif v > 1:
                    return db + v - 2
                nb = cur + w
                v = d[nb]
                if not v:
                    d[nb] = nv
                    ap(nb)
                elif v > 1:
                    return db + v - 2
            fb = nf
    return -1


def _flat_uni(rows, r, c):
    w, grid, d = _flat_grid(rows, r, c)
    start = grid.find(b"S")
    exit_ = grid.find(b"E")
    d[start] = 2
    fa = [start]
    da = 0
    while fa:
        da += 1
        nf = []
        ap = nf.append
        for cur in fa:
            nb = cur - 1
            if not d[nb]:
                d[nb] = 2
                ap(nb)
            nb = cur + 1
            if not d[nb]:
                d[nb] = 2
                ap(nb)
            nb = cur - w
            if not d[nb]:
                d[nb] = 2
                ap(nb)
            nb = cur + w
            if not d[nb]:
                d[nb] = 2
                ap(nb)
        if d[exit_]:
            return da
        fa = nf
    return -1


def solve_one(toks, i):
    r = int(toks[i])
    c = int(toks[i + 1])
    i += 2
    rows = toks[i:i + r]
    i += r
    w = c + 1
    blob = b"0".join(rows)
    sr, sc = divmod(blob.find(b"S"), w)
    er, ec = divmod(blob.find(b"E"), w)
    manhattan = abs(sr - er) + abs(sc - ec)
    if manhattan == 1:
        return 1, i
    if sr + er < r - 1:
        mask = int(b"0".join(rows[::-1]).translate(_TABLE), 2)
        s_bit = 1 << (sr * w + (c - 1 - sc))
        e_bit = 1 << (er * w + (c - 1 - ec))
    else:
        mask = int(blob.translate(_TABLE), 2)
        s_bit = 1 << ((r - 1 - sr) * w + (c - 1 - sc))
        e_bit = 1 << ((r - 1 - er) * w + (c - 1 - ec))
    open_cells = mask.bit_count()
    if open_cells > 500 and open_cells * 10 < r * c * 7:
        a = (mask >> 1) & mask
        b = (mask << 1) & mask
        d = (mask >> w) & mask
        e = (mask << w) & mask
        if ((a & b & (d | e)) | (d & e & (a | b))).bit_count() * 10 < open_cells:
            return _flat_uni(rows, r, c), i
    limbs = (r * w) // 30 + 1
    cap = open_cells * 28 // limbs
    ans = _bitset_bidir(w, mask, s_bit, e_bit, cap, manhattan, open_cells, limbs)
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
    toks = data.split()
    total = int(toks[0])
    idx = 1
    answers = []
    for _ in range(total):
        ans, idx = solve_one(toks, idx)
        answers.append(str(ans))
    text = "\n".join(answers) + "\n"
    if out_path is not None:
        with open(out_path, "w") as f:
            f.write(text)
    else:
        sys.stdout.write(text)


main()
