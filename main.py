"""Fastest maze shortest-path solver for make.fun.

Reads the single /input/<id>.in file (or MAKEFUN_INPUT_DIR), which holds
one or more grid mazes separated by one empty line, and writes one answer
per maze to /output/<id>.out (or MAKEFUN_OUTPUT_DIR): the number of moves
in a shortest 4-directional path from S to E, or -1 if there is none.

Method, per maze:
  * trivial cases first (S next to E, no walls, S or E walled in, a clear
    straight line);
  * a monotone-path check: if S can reach E moving only towards E (row
    bitmask DP over the S-E rectangle, horizontal closure by doubling),
    the Manhattan distance is the answer.  This settles open grids,
    pillar lattices and most low-wall random mazes in a few milliseconds
    where a cell-by-cell search needs tens of milliseconds, and it
    usually fails within the first few rows when it is going to fail;
  * otherwise, when the maze is mostly open and the Manhattan distance is
    small enough that whole-grid bitset BFS should beat a cell-by-cell
    search, run bidirectional BFS with Python integers as bit sets (one
    bit per byte of the maze text, the newline column acting as a wall
    column so moves never wrap), aborting to the plain search if it runs
    past a level cap (long corridors and perfect mazes, where bitset BFS
    is slow, never take this path: their wall share or Manhattan distance
    rules them out);
  * otherwise plain level-by-level BFS over a bytearray grid padded with
    a wall row top and bottom (the newline column, rewritten as '#',
    pads the sides), marking visited cells as walls so each neighbour
    test is a single byte comparison, stopping the level E is reached.
    Most mazes instead use bidirectional BFS, always expanding the
    smaller frontier, which wins big when one end sits in a small
    enclosed region and on looped mazes; very open mazes keep the plain
    search.
"""

import os

# Byte translation for the bitset search: open cells ('.', 'S', 'E') -> '1',
# everything else ('#', newline) -> '0', so int(text, 2) is the open mask.
_t = bytearray(b"0" * 256)
for _c in b".SE":
    _t[_c] = 49  # '1'
TRANS = bytes(_t)
del _t, _c


def bitset_bfs(block, width, s, e, cap):
    """Bidirectional BFS over integer bit sets.

    Returns the shortest-path length, -1 if unreachable, or None if the
    level cap is hit (caller falls back to the plain search).
    Bit i of a mask is byte len(block)-1-i of the block, because
    int(..., 2) reads the first character as the most significant bit;
    neighbour offsets +-1 and +-width are symmetric, so direction flips
    do not matter.
    """
    n = len(block)
    open_mask = int(block.translate(TRANS), 2)
    fa = 1 << (n - 1 - s)
    fb = 1 << (n - 1 - e)
    va = fa
    vb = fb
    rem = open_mask ^ fa ^ fb  # open cells neither side has reached
    da = db = 0
    while fa and fb:
        if da + db >= cap:
            return None
        da += 1
        fa = (fa << 1) | (fa >> 1) | (fa << width) | (fa >> width)
        if fa & vb:
            return da + db
        fa &= rem
        rem ^= fa
        va |= fa
        if not fa:
            break
        if da + db >= cap:
            return None
        db += 1
        fb = (fb << 1) | (fb >> 1) | (fb << width) | (fb >> width)
        if fb & va:
            return da + db
        fb &= rem
        rem ^= fb
        vb |= fb
    return -1


def plain_bfs(block, width, s, e):
    """Level-by-level BFS on a padded bytearray; visited cells become '#'."""
    g = bytearray(b"#" * width)
    g += block.replace(b"\n", b"#")
    g += b"#" * width
    s += width
    e += width
    g[s] = 35  # '#'
    front = [s]
    nxt = []
    d = 0
    while front:
        d += 1
        ap = nxt.append
        for p in front:
            q = p - 1
            if g[q] != 35:
                g[q] = 35
                ap(q)
            q = p + 1
            if g[q] != 35:
                g[q] = 35
                ap(q)
            q = p - width
            if g[q] != 35:
                g[q] = 35
                ap(q)
            q = p + width
            if g[q] != 35:
                g[q] = 35
                ap(q)
        if e in nxt:
            return d
        front.clear()
        front, nxt = nxt, front
    return -1


def monotone_path(block, width, sr, sc, er, ec):
    """True if E is reachable from S moving only towards E.

    Then a shortest path has exactly the Manhattan length.  DP over the
    rows of the S-E rectangle: each row's reachable set is a bitmask
    (leftmost column of the rectangle in the direction of travel is the
    most significant bit), seeded from the row above and closed to the
    right within open cells by repeated doubling.  The mask for a jump
    of k cells keeps only targets whose k-1 intermediate cells are open;
    doubling masks compose as mask & (mask >> k).
    """
    dr = 1 if er > sr else -1
    dc = 1 if ec > sc else -1
    c1, c2 = (sc, ec) if dc > 0 else (ec, sc)
    rect_w = c2 - c1 + 1
    full = (1 << rect_w) - 1
    prev = 0
    r = sr
    while True:
        row = block[r * width + c1:r * width + c2 + 1]
        if dc < 0:
            row = row[::-1]
        open_r = int(row.translate(TRANS), 2)
        seed = (1 << (rect_w - 1)) if r == sr else prev
        x = seed & open_r
        if x:
            if open_r == full:
                x = (1 << x.bit_length()) - 1
            else:
                step = 1
                mask = open_r
                while step < rect_w:
                    x |= (x >> step) & mask
                    step *= 2
                    if step < rect_w:
                        mask &= mask >> (step // 2)
        if r == er:
            return bool(x & 1)
        if not x:
            return False
        prev = x
        r += dr


def bi_bfs(block, width, s, e):
    """Bidirectional BFS, always expanding the smaller frontier.

    Two padded bytearray grids, one per side, visited cells marked as
    walls in that side's grid.  A neighbour open in the expanding side's
    grid but a wall in the other side's grid is a cell the other side
    has visited (it cannot be a real wall, being open in this grid), so
    the sides have met.  The first meeting gives da + db (depths after
    this expansion) as the shortest length: a meeting gives a path of
    at most da + db, and had a shorter path existed the two balls would
    have met at the earlier expansion that first made da + db reach its
    length.  Expanding the smaller frontier wins big when one end sits
    in a small enclosed region, and on looped mazes.
    """
    gb = bytearray(b"#" * width)
    gb += block.replace(b"\n", b"#")
    gb += b"#" * width
    ga = bytearray(gb)
    s += width
    e += width
    ga[s] = 35
    gb[e] = 35
    fa = [s]
    fb = [e]
    na = []
    nb = []
    da = db = 0
    while fa and fb:
        if len(fa) <= len(fb):
            da += 1
            ap = na.append
            for p in fa:
                q = p - 1
                if ga[q] != 35:
                    if gb[q] == 35:
                        return da + db
                    ga[q] = 35
                    ap(q)
                q = p + 1
                if ga[q] != 35:
                    if gb[q] == 35:
                        return da + db
                    ga[q] = 35
                    ap(q)
                q = p - width
                if ga[q] != 35:
                    if gb[q] == 35:
                        return da + db
                    ga[q] = 35
                    ap(q)
                q = p + width
                if ga[q] != 35:
                    if gb[q] == 35:
                        return da + db
                    ga[q] = 35
                    ap(q)
            fa.clear()
            fa, na = na, fa
        else:
            db += 1
            ap = nb.append
            for p in fb:
                q = p - 1
                if gb[q] != 35:
                    if ga[q] == 35:
                        return da + db
                    gb[q] = 35
                    ap(q)
                q = p + 1
                if gb[q] != 35:
                    if ga[q] == 35:
                        return da + db
                    gb[q] = 35
                    ap(q)
                q = p - width
                if gb[q] != 35:
                    if ga[q] == 35:
                        return da + db
                    gb[q] = 35
                    ap(q)
                q = p + width
                if gb[q] != 35:
                    if ga[q] == 35:
                        return da + db
                    gb[q] = 35
                    ap(q)
            fb.clear()
            fb, nb = nb, fb
    return -1

def solve(block):
    if not block.endswith(b"\n"):
        block += b"\n"
    width = block.find(b"\n") + 1  # columns + newline wall column
    cols = width - 1
    rows = len(block) // width
    s = block.find(b"S")
    e = block.find(b"E")
    sr, sc = divmod(s, width)
    er, ec = divmod(e, width)
    manhattan = abs(sr - er) + abs(sc - ec)
    if manhattan == 1:
        return 1
    walls = block.count(b"#")
    if walls == 0:
        return manhattan
    # S or E walled in (manhattan > 1 here, so they are not neighbours).
    for p, r, c in ((s, sr, sc), (e, er, ec)):
        if not ((c > 0 and block[p - 1] != 35)
                or (c < cols - 1 and block[p + 1] != 35)
                or (r > 0 and block[p - width] != 35)
                or (r < rows - 1 and block[p + width] != 35)):
            return -1
    cells = rows * cols
    open_cells = cells - walls
    if sr == er:
        lo, hi = (sc, ec) if sc < ec else (ec, sc)
        if b"#" not in block[sr * width + lo:sr * width + hi + 1]:
            return manhattan
    elif sc == ec:
        lo, hi = (sr, er) if sr < er else (er, sr)
        if b"#" not in block[lo * width + sc:hi * width + sc + 1:width]:
            return manhattan
    elif cells >= 900 and open_cells * 50 >= cells * 29:
        # At least 58% open: perfect/looped mazes and serpentines (about
        # 50% open, paths far longer than Manhattan) skip this check.
        if monotone_path(block, width, sr, sc, er, ec):
            return manhattan
    # Bitset BFS costs roughly a fixed amount per level per grid byte;
    # plain BFS costs roughly a fixed amount per open cell visited.
    # Measured on this machine, bitset wins while the path length stays
    # under about 1640 * open_fraction levels.  Only try it when the
    # maze is at least 60% open and even the Manhattan lower bound is
    # under that break-even level count; abort past the cap.
    if open_cells * 5 >= cells * 3:
        cap = 1640 * open_cells // cells
        if manhattan < cap:
            ans = bitset_bfs(block, width, s, e, cap + 32)
            if ans is not None:
                return ans
    # Bidirectional search is the default fallback: slightly slower than
    # plain on perfect mazes and serpentines, much faster on looped
    # mazes and when one end is enclosed.  Very open mazes that reach
    # here (monotone and bitset both declined) keep the plain search.
    if open_cells * 50 > cells * 41:
        return plain_bfs(block, width, s, e)
    return bi_bfs(block, width, s, e)


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    answers = [str(solve(block)) for block in data.split(b"\n\n") if block.strip()]
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as f:
        f.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
