"""Certificates for GILBREATH-SQUARE-KNIGHT.md. Python standard library only."""
from collections import Counter
from math import gcd, isqrt


def prime_check():
    # beta(r) counts the positive units in a partial wheel.
    beta = 0
    excess = []
    for r in range(210):
        beta += gcd(r, 210) == 1
        excess.append(4 * beta - r)
    assert beta == 48 and max(excess) == 3
    q = [n for n in range(3, 210) if all(n % d for d in range(2, isqrt(n) + 1))]
    fixed = [(j, p, (q[j + 1] - p) // 2) for j, p in enumerate(q) if p == 4*j + 1]
    assert fixed == [(1, 5, 1), (22, 89, 4), (27, 109, 2), (28, 113, 7)]
    assert [j for j, _, h in fixed if j % h == 0 and j >= 2*h] == [28]
    print("rank fixed points (index, prime, half-gap)", fixed)
    assert q[43] == 197
    return [(v-u)//2 for u, v in zip(q[:43], q[1:44])]


def diff_rows(values):
    while values:
        yield values
        values = [abs(b-a) for a, b in zip(values, values[1:])]


def spike_check(g):
    block = g[21:33]
    assert block == [3, 4, 2, 1, 2, 1, 2, 7, 2, 3, 1, 5]
    assert [h for h in range(1, 8) if gcd((113+2*h)*(117+2*h), 15) == 1] == [7]
    contacts = []
    for h in range(1, 8):
        block[7] = h
        rows = list(diff_rows(block))
        assert all(v < 2 or 21+i >= 3*t
                   for t, row in enumerate(rows) for i, v in enumerate(row))
        contacts.append((rows[7][0], rows[8][3]))
    assert contacts == [(0, 0), (1, 0), (0, 0), (1, 0), (0, 0), (1, 2), (2, 2)]

    # An entry (a,b) represents a+b*r for r=h-8 >= 0.
    row = [(v, 0) for v in block]
    row[7] = (8, 1)
    for _ in range(7):
        out = []
        for (a, b), (c, d) in zip(row, row[1:]):
            assert (a-c)*(b-d) >= 0
            out.append((abs(a-c), abs(b-d)))
        row = out
    assert row == [(k, 1) for k in (3, 4, 5, 4, 0)]
    assert list(diff_rows([a for a, b in row]))[1:] == [
        [1, 1, 1, 4], [0, 0, 3], [0, 3], [3]]
    print("contact readings at h=1..7", contacts)


def piece_check(g):
    # Keys are half-open intervals of gap labels.
    marks = {(x, x+t+1): h for t, row in enumerate(diff_rows(g))
             for x, h in enumerate(row) if h >= 2}
    assert [marks[base] for base in [(18, 20), (21, 29), (24, 33),
                                    (30, 36), (37, 42), (39, 43)]] == [2, 2, 2, 2, 2, 3]
    spans = []
    for x, y in sorted(marks):
        if spans and x < spans[-1][1]:
            spans[-1] = (spans[-1][0], max(spans[-1][1], y))
        else:
            spans.append((x, y))
    assert spans[-5:] == [(18, 20), (20, 21), (21, 36), (36, 37), (37, 43)]
    assert all(x - (y-x-1) >= 2 for x, y in spans)
    # Any span not swallowed by the candidate can be a separate tile.
    for margin in (1, 2):
        bases = [(a, b) for a in range(22) for b in range(33, 44)
                 if a - (b-a-1) >= margin
                 and all(y <= a or x >= b or (a <= x and y <= b) for x, y in spans)]
        common = [(20, 36), (20, 37), (21, 36), (21, 37)]
        assert bases == ([(18, 36)] if margin == 1 else []) + common
        print("minimum center clearance", margin, "possible contact bases", bases)


def square_profile(n):
    """Count unoriented Hamilton paths by omitted edges at the highest square."""
    b = isqrt(2*n-1)
    m = b*b//2
    adj = {i: [j for j in range(1, n+1) if i != j and isqrt(i+j)**2 == i+j]
           for i in range(1, n+1)}
    assert all(set(adj[j]) == {k*k-j for k in range(isqrt(j)+1, b+1)}
               for j in range(m+1, n+1))
    leaves = [i for i in adj if len(adj[i]) <= 1]
    omit = Counter()
    ends = Counter()
    closable = 0
    seen = set()

    def visit(start, i, used):
        nonlocal closable
        seen.add(i)
        if len(seen) == n:
            if leaves or start < i:
                missing = tuple(j for j in range(m+1, n+1) if not (used >> j & 1))
                assert set(missing) <= {start, i}
                omit[missing] += 1
                ends[tuple(sorted(k for k in (start, i) if k > m))] += 1
                closable += start in adj[i]
        else:
            for j in adj[i]:
                if j not in seen:
                    bit = 1 << max(i, j) if i+j == b*b else 0
                    visit(start, j, used | bit)
        seen.remove(i)

    # With a leaf the direction is fixed in advance, otherwise by endpoint order.
    if len(leaves) <= 2:
        for s in leaves[:1] or adj:
            visit(s, s, 0)
    assert closable % n == 0
    return omit, ends, closable//n


def square_check():
    for t, pairs in [(7, [(21, 28), (22, 27), (23, 26), (24, 25)]), (8, [(24, 25)])]:
        assert [(i, j) for i in range(3*t, 4*t+1) for j in range(i+1, 4*t+1)
                if isqrt(i+j)**2 == i+j] == pairs
    print("n, paths omitting 0/1/2 highest-square edges, cycles")
    for n in range(13, 33):
        omissions, ends, cycles = square_profile(n)
        assert cycles == int(n == 32)
        data = [sum(v for k, v in omissions.items() if len(k) == r) for r in range(3)]
        assert bool(sum(data)) == (n in {15, 16, 17, 23} or n >= 25)
        if n == 23:
            assert omissions == {(): 2, (22,): 1} and ends == {(): 2, (22,): 1}
        if n == 27:
            assert omissions == {(): 34, (27,): 1}
            assert ends == {(): 30, (25,): 1, (26,): 1, (27,): 3}
        if n == 28:
            assert omissions == {(): 46, (25,): 1, (26,): 2, (27,): 2, (28,): 1}
        print(n, *data, cycles)


# Numeric codes are x + width*y. Each slash separates two paths.
# Discovery used CP-SAT. The following witnesses are checked directly.
TRIANGLES = {
    1: "0",
    2: "0 / 1 / 2",
    3: "0 / 1 6 / 3 2 / 4",
    4: "1 8 6 0 9 2 4 / 12 5 3",
    5: "0 7 16 / 10 1 8 11 20 / 2 5 12 15 6 3 / 4",
    6: "3 / 30 / 5 9 1 12 25 14 10 2 6 19 15 4 8 0 13 24 20 7 18",
    7: "0 9 24 / 18 5 10 23 8 3 12 17 4 / 36 21 30 35 22 7 16 1 14 29 42 / 6 11 2 15 28",
    8: ("10 0 17 27 21 6 12 2 8 25 40 34 49 32 26 16 33 48 42 / 56 41 35 / 5 20 3 18 24 "
         "9 19 4 14 / 7 13 28 11 1"),
    9: ("46 63 56 39 32 13 24 7 14 3 10 27 20 1 12 29 36 19 0 / 6 / 54 37 18 11 30 23 16 "
         "5 22 15 8 / 64 47 40 21 4 / 72 55 48 31 38 45 28 9 2"),
    10: ("1 22 10 / 3 11 30 51 70 62 50 / 14 2 23 4 16 8 27 15 7 26 34 42 54 35 43 31 52 "
         "40 32 20 12 0 21 13 5 17 9 / 18 6 25 33 45 24 36 44 63 71 90 / 72 80 61 53 41 "
         "60 81"),
    11: ("0 13 22 45 68 55 34 57 48 69 78 99 90 67 88 / 100 77 56 47 60 39 18 9 30 7 16 3 "
         "12 33 46 37 28 5 14 1 24 11 2 15 38 25 4 17 26 49 58 35 44 23 36 27 40 / 110 89 "
         "66 79 70 / 10 19 6 29 8 / 50 59 80 / 20"),
}

# Each listed path closes back to its first vertex.
RECTANGLES = {
    6: ("0 8 4 17 28 32 21 10 23 34 26 30 19 6 2 15 11 3 7 18 14 25 12 1 9 5 16 29 33 22 "
         "35 27 31 20 24 13"),
    7: ("0 9 4 13 26 41 32 19 6 11 20 5 18 23 28 37 22 35 30 21 36 31 40 27 12 3 8 17 2 "
         "7 16 1 14 29 38 33 24 39 34 25 10 15"),
    8: ("0 10 20 5 15 30 47 37 31 14 4 21 27 12 6 23 38 44 34 40 25 35 45 28 11 1 16 33 "
         "43 26 41 24 18 8 2 19 9 3 13 7 22 39 29 46 36 42 32 17"),
    9: ("0 11 4 15 8 25 42 53 34 17 6 13 2 9 20 31 48 37 18 1 12 23 40 51 44 33 50 39 32 "
         "43 26 7 24 5 16 35 52 41 22 29 46 27 10 3 14 21 28 45 38 49 30 47 36 19"),
    10: ("0 12 4 25 13 1 20 32 51 43 31 50 42 54 35 16 24 5 26 7 19 38 59 47 55 36 48 56 "
         "37 58 46 34 53 41 33 45 57 49 28 9 17 29 8 27 39 18 6 14 2 10 22 30 11 3 15 23 "
         "44 52 40 21"),
    11: ("0 13 4 17 40 61 52 65 42 63 50 59 38 15 6 27 36 49 58 45 22 1 14 37 16 29 8 21 "
         "30 53 62 39 48 57 34 55 46 25 2 11 24 33 12 3 26 5 18 9 32 19 10 31 54 41 28 7 "
         "20 43 64 51 60 47 56 35 44 23"),
}


def decode(code, width, x=0, y=0):
    return [[(x+k % width, y+k//width) for k in map(int, chunk.split())]
            for chunk in code.split("/")]


def splice(paths, cycle, x, y):
    """Insert a cycle ending at column x-1 into the path starting at side x."""
    left = ((x-2, y+1), (x-1, y+3))
    right = ((x, y), (x+1, y+2))
    for k, path in enumerate(paths):
        for j, edge in enumerate(zip(path, path[1:])):
            if edge == right or edge == right[::-1]:
                a, b = left if edge == right else left[::-1]
                i = cycle.index(a)
                bridge = cycle[i:] + cycle[:i]
                if bridge[-1] != b:
                    bridge = bridge[:1] + bridge[:0:-1]
                assert bridge[-1] == b
                paths[k] = path[:j+1] + bridge + path[j+1:]
                return
    raise AssertionError("missing splice edge")


def knight_cover(n):
    """Construct an optimal path cover for the n-row Young triangle."""
    if n < 1:
        raise ValueError("expected a positive width")
    paths = []
    y = 0
    while n >= 12:
        n -= 6
        x = n
        strip = decode(TRIANGLES[6], 6, x, y)
        while x:
            w = 6 + x % 6
            (cycle,) = decode(RECTANGLES[w], w, x-w, y)
            splice(strip, cycle, x, y)
            x -= w
        paths.extend(strip)
        y += 6
    return paths + decode(TRIANGLES[n], n, y=y)


def validate(paths, board, close=False):
    edges = set()
    seen = set()
    for path in paths:
        assert path and len(set(path)) == len(path) and not seen.intersection(path)
        seen.update(path)
        for a, b in zip(path, path[1:] + path[:int(close)]):
            assert (a[0]-b[0])**2 + (a[1]-b[1])**2 == 5
            edges.add(frozenset((a, b)))
    assert seen == board
    return edges


def knight_check():
    for w, code in RECTANGLES.items():
        board = {(x, y) for x in range(w) for y in range(6)}
        cycles = decode(code, w)
        assert len(cycles) == 1
        edges = validate(cycles, board, True)
        assert frozenset(((0, 0), (1, 2))) in edges
        assert frozenset(((w-2, 1), (w-1, 3))) in edges
    for n in range(1, 65):
        paths = knight_cover(n)
        board = {(x, y) for y in range(n) for x in range(n-y)}
        edges = validate(paths, board)
        assert len(paths) == {2: 3, 3: 4, 5: 4}.get(n, (n+1)//2)
        if n == 6:
            assert frozenset(((0, 0), (1, 2))) in edges
    print("knight seeds and splice edges verified, constructed widths 1..64")


def switch_check():
    chains = [(18, 7), (9, 16, 20, 5, 11, 14),
              (2, 23, 13, 12, 4, 21, 15, 10, 6, 19, 17, 8, 1, 3, 22)]
    exits = {}
    for left in (0, 1):
        for right in (0, 1):
            width = 15 + left + right
            budget = len(knight_cover(width))
            assert budget == 8 + left*right
            edges = [(a, b) for chain in chains for a, b in zip(chain, chain[1:])]
            edges.extend([(7, 2 if left else 9), (14, 2 if right else 22)])
            adj = {v: set() for v in range(1, 24)}
            for a, b in edges:
                assert isqrt(a+b)**2 == a+b
                adj[a].add(b)
                adj[b].add(a)
            walk = [18]
            while True:
                choices = adj[walk[-1]].difference(walk)
                if len(choices) != 1:
                    break
                walk.append(choices.pop())
            success = len(walk) == 23
            if success:
                exits[left, right] = walk[-1]
            arcs = [(1, 2), (2, 3), (3, 4), (1, 4),
                    (1, 3) if left else (3, 1), (2, 4) if right else (4, 2)]
            transitive = all((a, c) in arcs for a, b in arcs for d, c in arcs if b == d)
            assert success == (budget <= 8) == (not transitive)
    assert exits == {(0, 0): 2, (1, 0): 9, (0, 1): 22}
    print("side bits and admissible square exits", exits)


if __name__ == "__main__":
    gaps = prime_check()
    spike_check(gaps)
    piece_check(gaps)
    square_check()
    knight_check()
    switch_check()
