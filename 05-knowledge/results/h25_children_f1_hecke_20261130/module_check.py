"""Replay exact module substitution and synchronized prime avoidance."""
from functools import cache
from itertools import permutations
from math import gcd, lcm, isqrt

from children import PORTS, EXTRA_PORTS, flip, height

SEEDS = [
    ((110, 92, 120, 48, 97, 66, 8), (71, 1012)),
    ((78, 124, 24, 112, 33, 69, 20), (91, 1244)),
]
FORMS = ((25, 136), (25, 272), (27, 272))

def ordinal(*blocks):
    out = []
    width = sum(map(len, blocks))
    for rows in blocks:
        offset = len(out)
        later = (1 << width) - (1 << (offset + len(rows)))
        out.extend(later | (r << offset) for r in rows)
    return tuple(out)

def framed(rows, marks, module, extra=0):
    out = ordinal(rows, *([(0,)] * extra), module, (0,))
    for i in range(len(rows)):
        if marks & (1 << i):
            out = flip(out, i, len(out) - 1)
    return out

def perm_profile(rows):
    n = len(rows)
    h = q = 0
    for order in permutations(range(n)):
        wrong = sum(not (rows[i] & (1 << j)) for i,j in zip(order, order[1:]))
        h += wrong == 0
        q += n+1 if wrong == 0 else wrong == 1
    return h, q

def subset_profile(rows):
    n = len(rows)
    full = (1 << n) - 1
    @cache
    def paths(last, unused):
        if not unused:
            return 1
        return sum(paths(i, unused ^ (1 << i)) for i in range(n)
                   if rows[last] & unused & (1 << i))
    counts = [1] + [sum(paths(i, s ^ (1 << i)) for i in range(n) if s & (1 << i))
                    for s in range(1, full+1)]
    return counts[-1], sum(h*counts[full ^ s] for s,h in enumerate(counts))

def main():
    for rows, profile in SEEDS:
        assert perm_profile(rows) == subset_profile(rows) == profile
    ports = [(rows, 1 << mark, a, b) for rows,mark,a,b in PORTS] + EXTRA_PORTS
    for module in ((0,), (2,0), (2,4,1), (6,12,8,1)):
        x,y = subset_profile(module)
        assert (y - (-1)**len(module)*x) % 3 == 0
        for core,marks,a,b in ports:
            assert height(framed(core, marks, module)) == a*x+b*y
        for (a,b), (lo,hi), (j,k) in zip(FORMS, ((0,2),(0,2),(1,3)), ((2,0),(3,1),(3,2))):
            for p, extra, scale in ((lo,j,1),(hi,k,7)):
                core, marks, _, _ = ports[p]
                assert height(framed(core, marks, module, extra)) == scale*(a*x+b*y)
    u,v = (SEEDS[0][1][i] * SEEDS[1][1][i] for i in range(2))
    assert (u,v) == (6461,1258928)
    assert all(gcd(a*u, b*v) == 1 for a,b in FORMS)
    primes = [p for p in range(2,1000) if all(p%d for d in range(2,isqrt(p)+1))]
    e = lcm(54, *(p-1 for p in primes if p != 3))
    for p in primes:
        if p != 3:
            assert all((a*pow(u,e,p) + b*pow(v,e,p)) % p for a,b in FORMS)
    assert [((a*pow(u,e,81) + b*pow(v,e,81)) % 81) for a,b in FORMS] == [80,54,56]
    for e in range(1, 9):
        n = [a*u**e+b*v**e for a,b in FORMS]
        assert all(gcd(n[i],n[j]) == 1 for i in range(3) for j in range(i))
    print("16 profile responses, six first-fork hosts, seed profiles and sieve through 997 verified.")

if __name__ == "__main__":
    main()
