"""Binary flag basis, one-column overlap theorem, and fixed-tour probe costs."""
from collections import Counter
from itertools import combinations

from palette_8_knight import TOUR as OLD

# KNIGHT.md, Attaining 63
NEW = (0, 10, 16, 1, 18, 35, 20, 5, 11, 26, 36, 30, 15, 21, 6, 23,
       29, 12, 2, 8, 25, 40, 57, 42, 27, 33, 48, 58, 52, 37, 43, 28,
       45, 62, 47, 53, 63, 46, 31, 14, 4, 19, 9, 3, 13, 7, 22, 39,
       54, 60, 50, 56, 41, 24, 34, 51, 61, 55, 38, 44, 59, 49, 32, 17)
GHOST = (26, 19, 25, 16, 11, 2, 8, 1)


def rank(vectors):
    pivots = {}
    for p in vectors:
        while p:
            j = p.bit_length()
            if j not in pivots:
                pivots[j] = p
                break
            p ^= pivots[j]
    return len(pivots)


def mesh(m, n):
    """Column stride 1, row stride n-1. Each bit marks a base coefficient."""
    board, p = [], 1
    for i in range(m):
        board.extend(p << j for j in range(n))
        for _ in range(n-1):
            p ^= p << 1
    return board


def scans(m, n, board):
    out = {}
    for u, value in enumerate(board):
        i, j = divmod(u, n)
        for name in (f"R{i}", f"C{j}", f"S{i+j}", f"D{i-j}"):
            out[name] = out.get(name, 0) ^ value
    return out


def flag(board, *, indexed=False):
    values = scans(8, 8, board)
    # Eight individual rows and seven column totals on the left children.
    base = [values[f"R{i}"] for i in range(8)]
    selected = []
    assignments = {
        2: "S0 S1 D1 S5 S9 D-1 S13 S14",
        4: "S2 S3 D-2 S4 S10 S12 S11 D-3",
        8: "D7 D6 D5 D4 D-4 D-5 D-6 D-7",
    }
    contacts = []
    for width, ids in assignments.items():
        for start in range(0, 8, width):
            subtotal = 0
            for b in range(start, start+width//2):
                subtotal ^= values[f"C{b}"]
            base.append(subtotal)
        for b, label in enumerate(ids.split()):
            index = int(label[1:])
            a = index-b if label[0] == "S" else index+b
            assert a // width == b // width
            if a // (width//2) == b // (width//2):
                contacts.append((a, b))
            selected.append(label)
    assert contacts == [(0, 0), (7, 7)]
    assert len(set(selected)) == 24
    assert set(values) - set(selected) - {s for s in values if s[0] in "RC"} == {
        "S6", "S7", "S8", "D0", "D2", "D3"}
    if indexed:
        coord = {(6, i): base[i] for i in range(8)}
        for n in range(3, 6):
            for i in range(1 << (n-3)):
                coord[n, i] = base[16-(1 << (n-2))+i]
        for j, name in enumerate(selected):
            coord[7+j//8, j % 8] = values[name]
        return coord
    assert rank(base) == 15
    keep = base + [values[x] for x in selected if x not in ("S0", "D7")]
    assert rank(keep) == 37
    return rank(keep + [values["S0"], values["D7"]])


def edge_words(tour):
    assert sorted(tour) == list(range(64))
    pairs = list(zip(tour, tour[1:]+tour[:1]))
    for i, j in pairs:
        r, c = divmod(i, 8)
        s, d = divmod(j, 8)
        assert (r-s)**2 + (c-d)**2 == 5
    generators = []
    for a in range(5):
        for b in range(1, 5):
            g = sum(1 << (8*a+b+v) for v in GHOST)
            assert not any(scans(8, 8, [(g >> i) & 1 for i in range(64)]).values())
            assert not g & 0x0101010101010101
            generators.append(sum((((g >> i) ^ (g >> j)) & 1) << k
                                  for k, (i, j) in enumerate(pairs)))
    assert rank(generators) == 20
    g = 0
    for i in range(1, 1 << 20):
        g ^= generators[(i & -i).bit_length()-1]
        yield g


def fixed_tour(tour, anchor, cuts, histogram):
    board = mesh(8, 8)
    lines = list(scans(8, 8, board).values())
    probes = [board[anchor]]
    probes += [board[i] ^ board[j] for k, (i, j)
               in enumerate(zip(tour, tour[1:]+tour[:1])) if k not in cuts]
    assert rank(probes) == rank(probes+lines) == len(probes)
    # Any cheaper scheme would leave r independent ghosts unseen, supported
    # on at most 8+r omitted tour edges, after augmenting its probe set.
    r = 58-len(probes)
    short = [x for x in edge_words(tour) if x.bit_count() <= 8+r]
    assert Counter(x.bit_count() for x in short) == histogram
    for basis in combinations(short, r):
        support = 0
        for x in basis:
            support |= x
        assert support.bit_count() > 8+r or rank(basis) < r
    print("fixed-tour optimum", len(probes), "forbidden dimension", r,
          "short ghost histogram", histogram)


def overlap_checks():
    for n in range(4, 65):
        for m in sorted({5, 6, 9, n}):
            vectors = mesh(m, n)
            delta = 2 if n & (n-1) == 0 else int((n-1) & (n-2) == 0)
            observed = rank(scans(m, n, vectors).values())
            assert observed == 3*(m+n)-9-delta, (m, n, observed)
    print("rectangles up to width 64 verified")


if __name__ == "__main__":
    overlap_checks()
    assert flag([1 << u for u in range(64)]) == 39
    assert flag(mesh(8, 8)) == 37
    print("prefix basis: ordinary rank 39, overlap rank 37")
    fixed_tour(OLD, 0, {20, 21, 23, 26, 40, 41, 54, 58, 62}, {6: 1, 8: 2, 10: 8})
    fixed_tour(NEW, 33, {3, 15, 22, 24, 30, 34, 44, 53, 59, 63},
               {2: 1, 6: 3, 8: 4, 10: 10})
