"""64-Maze Blitz solver: exact shortest path (4-directional) per maze.

Engines: extent-balanced bitset bidirectional BFS (eight layers per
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


def _bitset_bidir(w, mask, s_bit, e_bit, cap, manhattan, open_cells, limbs):
    """Bidirectional bitset BFS expanding visited balls.

    Bigint op cost is driven by digit length (bit_length), not by
    popcount, so dilating the whole visited ball costs the same as
    dilating just the frontier while skipping the unvisited-mask
    updates entirely. Eight layers per step; the meet is narrowed
    by scanning the step's balls from the first layer outward,
    which yields the exact distance. The balls fa/fb themselves
    are the visited sets, so no separate visited bitsets are kept.
    """
    fa = s_bit
    fb = e_bit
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
        if run >= 50:
            side = 1 - last
        if side != last:
            run = 0
        last = side
        run += 1
        if side == 0:
            da += 8
            f1 = ((fa << 1) | (fa >> 1) | (fa << w) | (fa >> w)) & mask
            f2 = f1 | ((f1 << 1) | (f1 >> 1) | (f1 << w) | (f1 >> w)) & mask
            f3 = f2 | ((f2 << 1) | (f2 >> 1) | (f2 << w) | (f2 >> w)) & mask
            f4 = f3 | ((f3 << 1) | (f3 >> 1) | (f3 << w) | (f3 >> w)) & mask
            f5 = f4 | ((f4 << 1) | (f4 >> 1) | (f4 << w) | (f4 >> w)) & mask
            f6 = f5 | ((f5 << 1) | (f5 >> 1) | (f5 << w) | (f5 >> w)) & mask
            f7 = f6 | ((f6 << 1) | (f6 >> 1) | (f6 << w) | (f6 >> w)) & mask
            fa = f7 | ((f7 << 1) | (f7 >> 1) | (f7 << w) | (f7 >> w)) & mask
            if da + db > safe and fa & fb:
                base = da + db - 8
                if f1 & fb:
                    return base + 1
                if f2 & fb:
                    return base + 2
                if f3 & fb:
                    return base + 3
                if f4 & fb:
                    return base + 4
                if f5 & fb:
                    return base + 5
                if f6 & fb:
                    return base + 6
                if f7 & fb:
                    return base + 7
                return base + 8
            if fa == f7:
                return -1
            fa_bl = fa.bit_length()
        else:
            db += 8
            f1 = ((fb << 1) | (fb >> 1) | (fb << w) | (fb >> w)) & mask
            f2 = f1 | ((f1 << 1) | (f1 >> 1) | (f1 << w) | (f1 >> w)) & mask
            f3 = f2 | ((f2 << 1) | (f2 >> 1) | (f2 << w) | (f2 >> w)) & mask
            f4 = f3 | ((f3 << 1) | (f3 >> 1) | (f3 << w) | (f3 >> w)) & mask
            f5 = f4 | ((f4 << 1) | (f4 >> 1) | (f4 << w) | (f4 >> w)) & mask
            f6 = f5 | ((f5 << 1) | (f5 >> 1) | (f5 << w) | (f5 >> w)) & mask
            f7 = f6 | ((f6 << 1) | (f6 >> 1) | (f6 << w) | (f6 >> w)) & mask
            fb = f7 | ((f7 << 1) | (f7 >> 1) | (f7 << w) | (f7 >> w)) & mask
            if da + db > safe and fb & fa:
                base = da + db - 8
                if f1 & fa:
                    return base + 1
                if f2 & fa:
                    return base + 2
                if f3 & fa:
                    return base + 3
                if f4 & fa:
                    return base + 4
                if f5 & fa:
                    return base + 5
                if f6 & fa:
                    return base + 6
                if f7 & fa:
                    return base + 7
                return base + 8
            if fb == f7:
                return -1
            fb_bl = fb.bit_length()
        layers += 8
        if layers >= next_check:
            if layers >= cap:
                return ("CAP",)
            visited = fa.bit_count() + fb.bit_count()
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
                        return ("HO", remaining, flat_visited)
            v_oldest = v_older
            v_older = v_newer
            v_newer = visited
            next_check = layers + 16


def _flat_grid(rows, r, c):
    w = c + 2
    wall_row = b"#" * w
    grid = wall_row + b"#" + b"##".join(rows) + b"#" + wall_row
    return w, grid, list(grid.translate(_DTABLE))


def _flat_bidir(rows, r, c):
    # d: 0 open, 1 wall, 2 visited by A, 4 visited by B. Expanding
    # one layer at a time, the first touch gives da + db exactly.
    w, grid, d = _flat_grid(rows, r, c)
    start = grid.find(b"S")
    exit_ = grid.find(b"E")
    d[start] = 2
    d[exit_] = 4
    fa = [start]
    fb = [exit_]
    da = db = 0
    while fa and fb:
        if len(fa) <= len(fb):
            da += 1
            nf = []
            ap = nf.append
            for cur in fa:
                nb = cur - 1
                v = d[nb]
                if not v:
                    d[nb] = 2
                    ap(nb)
                elif v == 4:
                    return da + db
                nb = cur + 1
                v = d[nb]
                if not v:
                    d[nb] = 2
                    ap(nb)
                elif v == 4:
                    return da + db
                nb = cur - w
                v = d[nb]
                if not v:
                    d[nb] = 2
                    ap(nb)
                elif v == 4:
                    return da + db
                nb = cur + w
                v = d[nb]
                if not v:
                    d[nb] = 2
                    ap(nb)
                elif v == 4:
                    return da + db
            fa = nf
        else:
            db += 1
            nf = []
            ap = nf.append
            for cur in fb:
                nb = cur - 1
                v = d[nb]
                if not v:
                    d[nb] = 4
                    ap(nb)
                elif v == 2:
                    return da + db
                nb = cur + 1
                v = d[nb]
                if not v:
                    d[nb] = 4
                    ap(nb)
                elif v == 2:
                    return da + db
                nb = cur - w
                v = d[nb]
                if not v:
                    d[nb] = 4
                    ap(nb)
                elif v == 2:
                    return da + db
                nb = cur + w
                v = d[nb]
                if not v:
                    d[nb] = 4
                    ap(nb)
                elif v == 2:
                    return da + db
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


def _compressed(w, mask, jm, jc, r, c, srow, erow, sc, ec, flip, rows):
    """Bidirectional lazy Dijkstra over the corridor-compressed graph.

    Nodes are S, E and junction cells (from the precomputed
    junction mask jm); degree-2 chains become weighted edges
    discovered by walking them on demand from either side. Walked
    chain cells are marked so each chain is walked at most once;
    dead ends are discarded. The walk tries the straight
    direction first and measures chain length per straight
    segment, so a corridor cell costs only a few grid lookups.
    The search stops when the two heap tops sum to at least the
    best complete path found through a shared node.
    """
    import heapq

    if flip:
        layout = b"#".join(row[::-1] for row in rows)
    else:
        layout = b"#".join(row[::-1] for row in rows[::-1])
    d = list((b"#" * w + layout + b"#" * w).translate(_DTABLE))
    jmb = bytearray(len(d))
    m = jm
    while m:
        lsb = m & -m
        jmb[lsb.bit_length() - 1 + w] = 1
        m ^= lsb
    start = (srow + 1) * w + (c - 1 - sc)
    exit_ = (erow + 1) * w + (c - 1 - ec)
    d[start] = 3
    d[exit_] = 4
    jmb[start] = 1
    n = len(d)
    dist_a = [-1] * n
    dist_b = [-1] * n
    dist_a[start] = 0
    dist_b[exit_] = 0
    heap_a = [start]
    heap_b = [exit_]
    push = heapq.heappush
    pop = heapq.heappop
    mu = -1
    while heap_a and heap_b:
        if mu >= 0 and heap_a[0] // n + heap_b[0] // n >= mu:
            return mu
        if heap_a[0] <= heap_b[0]:
            heap, dist, other = heap_a, dist_a, dist_b
        else:
            heap, dist, other = heap_b, dist_b, dist_a
        du, u = divmod(pop(heap), n)
        if du != dist[u]:
            continue
        if other[u] >= 0:
            cand = du + other[u]
            if mu < 0 or cand < mu:
                mu = cand
        for dir0 in (-1, 1, -w, w):
            nb = u + dir0
            v_nb = d[nb]
            if v_nb == 1 or v_nb == 2:
                continue
            cur = nb
            dir_ = dir0
            length = 1
            seg = cur
            while True:
                v = d[cur]
                if v == 4 or jmb[cur]:
                    if dir_ == 1 or dir_ == -1:
                        length += cur - seg if cur >= seg else seg - cur
                    else:
                        length += (cur - seg) // w if cur >= seg else (seg - cur) // w
                    if v != 4:
                        d[cur] = 3
                    v = cur
                    break
                d[cur] = 2
                v = d[cur + dir_]
                if v in (0, 3, 4):
                    cur += dir_
                    continue
                if dir_ == 1 or dir_ == -1:
                    length += cur - seg if cur >= seg else seg - cur
                    side1 = cur - w
                    side2 = cur + w
                else:
                    length += (cur - seg) // w if cur >= seg else (seg - cur) // w
                    side1 = cur - 1
                    side2 = cur + 1
                v1 = d[side1]
                if v1 in (0, 3, 4):
                    dir_ = side1 - cur
                    cur = side1
                    seg = cur
                    length += 1
                    continue
                v2 = d[side2]
                if v2 in (0, 3, 4):
                    dir_ = side2 - cur
                    cur = side2
                    seg = cur
                    length += 1
                    continue
                v = -1
                break
            if v >= 0:
                nd = du + length
                if dist[v] < 0 or nd < dist[v]:
                    dist[v] = nd
                    push(heap, nd * n + v)
                if other[v] >= 0:
                    cand = nd + other[v]
                    if mu < 0 or cand < mu:
                        mu = cand
    return mu


def _line_scan(rows, r, c, sr, sc, er, ec):
    """Exact answer for a one-row or one-column maze.

    With a single row (or a single column) there is exactly one
    candidate route: walk straight from S to E. The distance is
    the gap between the two cells when every cell in between is
    open, and -1 as soon as one wall blocks the corridor, since
    no detour exists in a straight line. Scanning the slice
    directly avoids building any bitset or grid structure.
    """
    if r == 1:
        lo, hi = (sc, ec) if sc < ec else (ec, sc)
        if b"#" in rows[0][lo:hi + 1]:
            return -1
        return hi - lo
    lo, hi = (sr, er) if sr < er else (er, sr)
    for k in range(lo, hi + 1):
        if rows[k][0:1] == b"#":
            return -1
    return hi - lo


def solve_one(lines, i):
    rc = lines[i].split()
    r = int(rc[0])
    c = int(rc[1])
    i += 1
    rows = lines[i:i + r]
    i += r
    w = c + 1
    blob = b"0".join(rows)
    sr, sc = divmod(blob.find(b"S"), w)
    er, ec = divmod(blob.find(b"E"), w)
    manhattan = abs(sr - er) + abs(sc - ec)
    if r == 1 or c == 1:
        return _line_scan(rows, r, c, sr, sc, er, ec), i
    if manhattan == 1:
        return 1, i
    if sr + er < r - 1:
        mask = int(b"0".join(rows[::-1]).translate(_TABLE), 2)
        srow, erow = sr, er
    else:
        mask = int(blob.translate(_TABLE), 2)
        srow, erow = r - 1 - sr, r - 1 - er
    s_bit = 1 << (srow * w + (c - 1 - sc))
    e_bit = 1 << (erow * w + (c - 1 - ec))
    open_cells = mask.bit_count()
    if open_cells <= 64:
        # Tiny maze: a plain deque BFS over the raw rows beats
        # every engine's setup cost (junction pricing, bitset
        # limbs, hand-over checks), and with at most 64 open
        # cells the frontier can never grow large.
        from collections import deque

        dist = [-1] * (r * c)
        start = sr * c + sc
        goal = er * c + ec
        dist[start] = 0
        queue = deque([start])
        while queue:
            cur = queue.popleft()
            if cur == goal:
                break
            cr, cc = divmod(cur, c)
            nd = dist[cur] + 1
            for nr, nc in ((cr - 1, cc), (cr + 1, cc), (cr, cc - 1), (cr, cc + 1)):
                if 0 <= nr < r and 0 <= nc < c and rows[nr][nc:nc + 1] != b"#":
                    nxt = nr * c + nc
                    if dist[nxt] < 0:
                        dist[nxt] = nd
                        queue.append(nxt)
        return dist[goal], i
    jc = -1
    if open_cells > 500 and open_cells * 10 < r * c * 7:
        a = (mask >> 1) & mask
        b = (mask << 1) & mask
        d = (mask >> w) & mask
        e = (mask << w) & mask
        jm = (a & b & (d | e)) | (d & e & (a | b))
        jc = jm.bit_count()
        if jc * 10 < open_cells:
            if open_cells > 1500 and manhattan > 100:
                return _compressed(w, mask, jm, jc, r, c, srow, erow, sc, ec, sr + er < r - 1, rows), i
            return _flat_uni(rows, r, c), i
    limbs = (r * w) // 30 + 1
    cap = open_cells * 40 // limbs
    ans = _bitset_bidir(w, mask, s_bit, e_bit, cap, manhattan, open_cells, limbs)
    if isinstance(ans, tuple):
        use_comp = False
        if 0 <= jc and open_cells > 1500:
            if ans[0] == "CAP":
                use_comp = jc * 20 < open_cells * 7
            else:
                _, remaining, flat_visited = ans
                comp_est = flat_visited * 115 + (jc * flat_visited // open_cells) * 300
                bitset_est = remaining * (350 + limbs * 36 // 10)
                use_comp = comp_est * 20 < bitset_est * 17 and comp_est < flat_visited * 140
        if use_comp:
            return _compressed(w, mask, jm, jc, r, c, srow, erow, sc, ec, sr + er < r - 1, rows), i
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
        data = data.replace(b"\r\n", b"\n")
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
