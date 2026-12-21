"""Order-five tournament classes from projected Petersen octagon reversals."""
from collections import Counter
from itertools import combinations, permutations
from functools import reduce
from operator import xor


def check(valid):
    if not valid:
        raise AssertionError("octagon check failed")


V = range(5)
E = list(combinations(V, 2))
T = range(1024)
P = list(permutations(V))
ALL = 1023


def bit(i, j):
    return 1 << E.index(tuple(sorted((i % 5, j % 5))))


def beats(t, i, j):
    return (i > j) ^ bool(t & bit(i, j))


def degrees(t):
    return [sum(beats(t, i, j) for j in V if i != j) for i in V]


def scores(t):
    return ''.join(map(str, sorted(degrees(t))))


def parity(t):
    return sum((d % 2) << i for i, d in enumerate(degrees(t)))


def rename(t, p):
    return sum(bit(i, j) for i, j in E if beats(t, p[i], p[j]))


def relabel_set(edges, p):
    return sum(bit(p[i], p[j]) for i, j in E if bit(i, j) & edges)


def span(masks):
    return frozenset(reduce(xor, s, 0) for r in range(len(masks)+1)
                     for s in combinations(masks, r))


def mult(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


spokes = [bit(i-1, i+1) | bit(i-2, i+2) for i in V]
flips = [ALL ^ f for f in spokes]
frames = {tuple(sorted(relabel_set(g, p) for g in flips)) for p in P}
U = span(flips)
cuts = span([sum(bit(i, j) for j in V if j != i) for i in V])
check(len(frames) == 6 and len(U) == len(cuts) == 16 and U & cuts == {0})
check(len({parity(u) for u in U}) == 16)
for i, g in enumerate(flips):
    check(parity(g) ^ parity(0) == 31 ^ (1 << i))

# Test each projection on the full repaired chart list.
charts = [k for k in range(2, 125, 5) if all((a + b*k) % 125
          for a in range(1, 6) for b in range(-5, 6) if b and abs(b)+a <= 6)]
check(len(charts) == 21 and 57 in charts)
for k in charts:
    counts = Counter()
    for j in range(125):
        labels = [x % 5 for x in (j, j+1, j+k, j+1+k)]
        mask = sum(spokes[i] for i in labels)
        check(len(set(labels)) == 4 and mask == flips[(j+4) % 5])
        counts[mask] += 1
    check(counts == Counter({g: 25 for g in flips}))

# Independent construction by paths and two-edge matchings.
paths = {sum(bit(i, j) for i, j in zip(p, p[1:])) for p in P}
matches = {bit(*e) | bit(*f) for e, f in combinations(E, 2) if set(e).isdisjoint(f)}
masks = Counter(u for frame in frames for u in span(frame))
check(len(paths) == 60 and len(matches) == 15)
check(masks == Counter({0: 6}) + Counter(paths) + Counter({ALL ^ m: 2 for m in matches}))

canonical = {t: min(rename(t, p) for p in P) for t in T}
reps = sorted(set(canonical.values()), key=lambda t: (scores(t), t))
check(reps == [0, 11, 5, 9, 2, 4, 8, 10, 12, 40, 41, 76])
cls = [reps.index(canonical[t]) for t in T]
L = [cls.count(i) for i in range(12)]
trans = {t for t in T if scores(t) == '01234'}
old = {t ^ c for t in trans for c in cuts}
check(len(trans) == 120 and len(old) == 384)
C = []
for t in T:
    row = [0]*12
    for mask, cnt in masks.items():
        row[cls[t ^ mask]] += cnt
    h = 6*(t in trans) + 2*sum(t ^ m in trans for m in matches) + sum(t ^ p in trans for p in paths)
    check(row[0] == h and sum(row) == 96)
    C.append(row)
check(all(C[t] == C[canonical[t]] for t in T))
C = [C[t] for t in reps]

profiles = Counter()
for t in T:
    if parity(t):
        continue
    counts = Counter(cls[t ^ u] for u in U)
    vec = tuple(counts[i] for i in range(12))
    check(sum(t ^ u in old for u in U) == 6)
    profiles[vec] += 1
check(sorted(profiles.values()) == [4, 20, 20, 20])
for v, n in sorted(profiles.items()):
    print("profile", ''.join(map(str, v)), n)
for i in range(12):
    for j in range(12):
        check(L[i]*C[i][j] == 6*sum(n*v[i]*v[j] for v, n in profiles.items()))
        check((C[i] == C[j]) == (C[i][0] == C[j][0]))
power = C
for r in range(1, 5):
    check(sum(power[i][i] for i in range(12)) == 96**r + 32**r + 2*16**r)
    power = mult(power, C)

codes = set()
for i, t in enumerate(reps):
    s = scores(t)
    side = s.count('4')-s.count('0')
    h = C[i][0]
    codes.add((h, side))
    print(i, t, s, L[i], h, side)
check(len(codes) == 12 and len({tuple(r) for r in C}) == 9)
regular = [t for t in T if scores(t) == '22222']
exceptions = {tuple(sorted(cls[t ^ g] for g in flips)) for t in regular}
check(exceptions == {(6, 6, 7, 7, 7), (7, 7, 7, 7, 7)})
print("21 charts, 6 frames, 64 components, 4 profiles, rank 4, 9 row types, 12 codes")
