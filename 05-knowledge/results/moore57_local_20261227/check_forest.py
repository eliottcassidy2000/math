"""Forest determinant, field clocks and simultaneous record tests."""
from fractions import Fraction
from itertools import combinations
from math import comb, gcd, isqrt, prod


def graph(vertices):
    return {(x, y) for x, y in combinations(sorted(vertices), 2)
            if isqrt(x+y)**2 == x+y}


def matching(vertices, edges, t=1):
    """Permutation expansion of det(I+tL) on a forest."""
    deg = {v: sum(v in e for e in edges) for v in vertices}
    value, pairs = 0, 0
    for m in range(len(vertices)//2+1):
        for M in combinations(edges, m):
            hit = {v for e in M for v in e}
            if len(hit) != 2*m:
                continue
            pairs += m == 2
            value += (-t*t)**m * prod(1+deg[v]*t for v in vertices if v not in hit)
    defect = sum(comb(d-1, 2) for d in deg.values())
    assert pairs == comb(len(edges), 2)-2*len(edges)+len(vertices)-defect
    return value, pairs, defect


V = set(range(1, 13))
S = V | {16, 17, 18}
T = (S-{11}) | {21}
for U in (V, S, T):
    print("vertices, edges, rooted determinant, pairs, defect",
          len(U), len(graph(U)), *matching(U, graph(U)))
assert graph(T) == (graph(S)-{(5, 11)}) | {(4, 21)}
for old, center in [(11, 4), (12, 5)]:
    good = []
    for k in range(5, 8):
        x = k*k-center
        if graph((S-{old}) | {x})-graph(S) == {(center, x)}:
            good.append(x)
    print("replacement", old, "valid at k=5..7", good)
    assert good == ([21, 45] if old == 11 else [44])
original, repaired = 144*21*52, 144*20*52
assert [matching(U, graph(U))[0] for U in (V, S, T)] == [9240, original, repaired]
for t in range(16):
    a = matching(S, graph(S), t)[0]
    b = matching(T, graph(T), t)[0]
    assert a*(1+4*t)*(1+t)**2 == b*(1+6*t+10*t**2+4*t**3)
assert 6*9240 == 55440 == 11*5040

for x in [14, 56, 7, -8]:
    a, b = 1, x
    j = 1
    while b % 71:
        a, b = b, (x*b-a) % 71
        j += 1
    print("path parameter, first zero, preceding term", x, j, a)
    assert j == {14: 6, 56: 34, 7: 34, -8: 4}[x] and a in (1, 70)
roots = [r for r in range(71) if (r**3-8*r*r-8*r+1) % 71 == 0]
assert roots == [14, 66, 70] and all(pow(r, 5, 71) == 70 for r in roots)
assert all(pow(22, i, 71) != 1 for i in range(1, 70))
print("scan roots", roots)

P = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53)
bound = 24259796886124800
assert prod(P) > bound


def profiles(i=0, n=1, maxa=bound.bit_length(), tau=1, sigma=1):
    yield n, tau, sigma
    p = P[i]
    for a in range(1, maxa+1):
        if n*p**a > bound:
            break
        yield from profiles(i+1, n*p**a, a, tau*(a+1), sigma*(p**(a+1)-1)//(p-1))


H, A = [], []
items = sorted(profiles())
for n, d, s in items:
    if not H or d > H[-1][1]:
        H.append((n, d, s))
    if not A or s*A[-1][0] > A[-1][2]*n:
        A.append((n, d, s))
N = 293318625600
print("record profiles", len(items), "through", bound)
for title, L in [("highly composite", H), ("superabundant", A)]:
    print(title)
    print("ranks", [(i+1, n, d) for i, (n, d, s) in enumerate(L)
                    if n in (5040, 55440, N)])
    for base in (original, repaired, 256):
        row = next((i+1, n) for i, (n, d, s) in enumerate(L) if n % base == 0)
        print("first multiple", base, row)
        assert row[1] == (8648640 if base == original else
                          8995104518400 if L is H else bound)
assert H[90][:2] == (N, 5040) and N % original == 0 and N % repaired
assert max(n for n, d, s in A if n <= N) == 160626866400
assert H[18][0] == A[18][0] == 5040 and H[27][0] == A[23][0] == 55440
assert original*55 == 8648640
assert prod(P[:5]) == 2310 and sum(P[:5]) == 28
assert sum(i for i in range(1, 28) if 28 % i == 0) == 28
assert gcd(N, repaired)*4 == repaired

# Strict rational separators of the nine largest log_p((a+1)/a) values.
picks = (2, 3, 2, 5, 2, 3, 7, 2, 11)
cut = (900, 600, 500, 420, 400, 360, 340, 300, 280)
count = {p: 0 for p in P[:6]}
z = 1
for p, c in zip(picks, cut):
    a = count[p]+1
    assert (a+1)**1000 > a**1000*p**c
    count[p] += 1
    for q, j in count.items():
        assert (j+2)**1000 < (j+1)**1000*q**c
    z *= p
print("Ninth superior record", z)
assert z == 55440
