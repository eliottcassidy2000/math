"""Marked Hamiltonian probes, the first jump of cubic inflation and its prefix flags."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from math import gcd

from gilbreath_chanpak_100 import add, explore, pair, paths, delete
from palette_8_knight import line_reading, TOUR


def marked():
    root = add((4, 1, 34, 7, 15, 91, 31), 21)
    graph, _ = explore(root, 0)
    blocks = sorted(graph, key=lambda c: (c[1] >> 3 & 1, pair(c)))
    q = [delete(c, 7) for c in blocks]
    totals = [tuple(paths(add(a, m))[1] for a in q) for m in range(128)]

    def diff(m, n):
        return tuple(a-b for a, b in zip(totals[m], totals[n]))

    D = [diff(m, m ^ 10) for m in (7, 19, 22)]
    assert totals[21] == (127, 133, 139)*2
    assert list(zip(*D))[:3] == [(-42, -46, -46), (-34, -32, -34), (-26, -16, -22)]
    for idx, (r, s, t) in enumerate(zip(*D)):
        x, b = idx % 3, idx // 3
        j = 4+x+3*b
        assert 2*t-3*r == 34*(-1)**b
        assert (5*s) % 9 == pow(5, j, 9)
        assert (r//2+13*s-74*t) % 703 == pow(27, j, 703)
        assert (5*s)**2 % 9 == pow(7, j, 9)
        assert (5*s)**3 % 9 == pow(-1, j, 9)
        assert diff(34, 40)[idx] % 9 == pow(5, j, 9)
    print("masks, path counts", {m: totals[m] for m in (7, 13, 19, 25, 22, 28)})
    for p, generators in [(9, (5, 2)), (19, (8, 12)), (37, (27, 11))]:
        for g in generators:
            pairs = []
            for i, j in combinations(range(128), 2):
                d = diff(i, j)
                if gcd(d[0], p) == 1 and all(v % p == d[0]*pow(g, k, p) % p
                                             for k, v in enumerate(d)):
                    pairs.append((i, j))
            assert pairs == ([(19, 25), (34, 40)] if (p, g) == (9, 5) else [])
    assert not any(all((v-h[0]*pow(5, i, 9)) % 9 == 0 for i, v in enumerate(h))
                   and gcd(h[0], 9) == 1 for h in totals)
    assert [i for i in range(256) if line_reading(i, 8) == 0] == [0, 68]
    def bit(i):
        return (68 >> ((i % 8-i//8) % 8)) & 1
    assert sum(bit(a)^bit(b) for a, b in zip(TOUR, TOUR[1:]+TOUR[:1])) == 32


def walk(q, profile):
    """Weighted quotient walks with given local ordered path-cover counts."""
    n = len(q)
    @lru_cache(None)
    def step(i, c):
        weight = 1
        for j, v in enumerate(c):
            weight *= profile[j][v]
        for j in range(n):
            if (q[i] >> j) & 1 and c[j]+1 < len(profile[j]):
                weight += step(j, c[:j]+(c[j]+1,)+c[j+1:])
        return weight
    return sum(step(i, (0,)*i+(1,)+(0,)*(n-i-1)) for i in range(n))


def orbit_flags():
    q = (2, 4, 1)
    rows = tuple((1 << (3*i+(j+1) % 3)) | (7 << (3*((i+1) % 3)))
                 for i in range(3) for j in range(3))
    def generate(path, used):
        if len(path) == 9:
            yield path
            return
        available = (rows[path[-1]] if path else 511) & ~used
        while available:
            v = available & -available
            available -= v
            yield from generate(path + (v.bit_length()-1,), used | v)
    def key(path):
        runs = [[], [], []]
        first = path[0]//3
        last = None
        for v in path:
            i = (v//3-first) % 3
            if i != last:
                runs[i].append([])
            runs[i][-1].append(v % 3)
            last = i
        k = sum(map(len, runs))
        order = range(3) if k <= 6 else reversed(range(3))
        bits = []
        for j in order:
            s = runs[j]
            if len(s) == 2:
                bits.append(len(s[0])-1)
            if len(s) == 3:
                bits.append(int((s[1][0]-s[0][0]) % 3 != 1))
        ell = min(k-3, 9-k)
        return k, sum(x << j for j, x in enumerate(reversed(bits)))
    flags, reversal = Counter(), {}
    for path in generate((), 0):
        k, b = key(path)
        ell = min(k-3, 9-k)
        bits = tuple((b >> j) & 1 for j in reversed(range(min(3, k-3))))
        flags[bits[:ell], bits[ell:]] += 1
        rev = tuple(3*(-(v//3) % 3)+(-v % 3) for v in reversed(path))
        assert reversal.setdefault((k, b), key(rev)) == key(rev)
    assert len(flags) == 39 and set(flags.values()) == {81}
    assert sum(flags.values()) == paths(rows)[1] == 3159
    fibers = Counter(prefix for prefix, suffix in flags)
    assert Counter(fibers.values()) == {1: 8, 3: 4, 5: 2, 9: 1}
    tri = (0, 3, 6, 6)
    assert walk(q, (tri,)*3) == 117*27
    assert walk((8, 1, 3, 6), (tri,)*4) == 2977*81
    print("orbits, prefix fiber distribution", len(flags), dict(Counter(fibers.values())))
    assert len(reversal) == 39 and all(reversal[y] == x for x, y in reversal.items())
    return reversal


def small_tests():
    unit, pair2 = (0, 1), (0, 1, 2)
    chain, cycle = (0, 1, 6, 6), (0, 3, 6, 6)
    for q in [(2, 4, 1), (8, 1, 3, 6), (16, 9, 3, 5, 14)]:
        n = len(q)
        through = [0]*n
        for k in range(3, n+1):
            for p in permutations(range(n), k):
                if p[0] == min(p) and all((q[a] >> b) & 1 for a,b in zip(p,p[1:]+p[:1])):
                    for i in p:
                        through[i] += 1
        for f in product((unit, pair2, chain, cycle), repeat=n):
            h = walk(q, f)
            r = h * pow(3, -f.count(cycle), 8) % 8
            assert (r-1-2*sum(through[i] for i in range(n) if f[i] == unit)) % 4 == 0
            if set(f) <= {chain, cycle}:
                assert (r-walk(q, (chain,)*n) -
                        4*sum(through[i] for i in range(n) if f[i] == cycle)) % 8 == 0
    print("mod 4 and mod 8 checks passed")


if __name__ == "__main__":
    marked()
    orbit_flags()
    small_tests()
