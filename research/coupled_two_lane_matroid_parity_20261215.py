"""Replay two coupled lanes over F2, including support-two compression."""
from collections import Counter

D, H = 4, 4
N = 1 << D
FULL = (1 << N) - 1

def add(s, x):
    return s | sum(1 << (i ^ x) for i in range(N) if s >> i & 1)

def min_cover(rows):
    reached = {1}
    for m in range(D + 1):
        if FULL in reached:
            return m
        nxt = {add(add(s, a), b) for s in reached for a,b in rows}
        if nxt == reached:
            return None
        reached = nxt
    return None

def parity(rows):
    reached = {1}
    for a,b in rows:
        for s in tuple(reached):
            u = add(add(s, a), b)
            if u.bit_count() == 4 * s.bit_count():
                reached.add(u)
    return max(s.bit_count().bit_length() // 2 for s in reached) 

seed = 20261215
def rand():
    global seed
    seed = (1664525*seed+1013904223) % (1<<32)
    return seed >> 28

counts = Counter()
for _ in range(2000):
    a, b = [rand() for _ in range(H+1)], [rand() for _ in range(H+1)]
    rows = []
    for t in range(1<<H):
        u, v = a[0], b[0]
        for i in range(H):
            if t>>i&1:
                u ^= a[i+1]
                v ^= b[i+1]
        rows.append((u,v))
    small = [r for t,r in enumerate(rows) if t.bit_count() <= 2]
    m, nu = min_cover(rows), parity(rows)
    assert m == min_cover(small)
    assert nu == parity(small)
    assert m is None or m == D-nu
    counts[m] += 1
assert counts == {2: 1971, 3: 2, None: 27}
print("2000 coupled banks:", dict(counts))
