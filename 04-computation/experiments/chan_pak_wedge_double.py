"""Certificates for the Cramer double lift. Run with python3 -B."""
from itertools import combinations
from math import gcd, isqrt

DATA = [
    (115, "1101111111111111011111111110", 253, "1110001111010111111111111111", 122),
    (121, "1111111111111101011111111110", 237, "1110011101100111011111111111", 154),
]


def core(s):
    rows = [0]*8
    for d, (i, j) in zip(s, combinations(range(8), 2)):
        if d == '0':
            i, j = j, i
        rows[i] |= 1 << j
    return rows


def apex(out, w):
    return [row | ((1-((w >> i) & 1)) << len(out)) for i, row in enumerate(out)] + [w]


def reach(out, i):
    r = 1 << i
    for _ in out:
        for j, row in enumerate(out):
            if r >> j & 1:
                r |= row
    return r+1 == 1 << len(out)


def profile(out, w=0):
    n = len(out)
    full = (1 << n)-1
    starts, ends = [[0]*n for _ in range(full+1)], [[0]*n for _ in range(full+1)]
    paths = [1]*(full+1)
    for a in range(1, full+1):
        for i in range(n):
            if a >> i & 1:
                r = a ^ (1 << i)
                starts[a][i] = 1 if not r else sum(
                    x for j, x in enumerate(starts[r]) if out[i] >> j & 1)
                ends[a][i] = 1 if not r else sum(
                    x for j, x in enumerate(ends[r]) if not (out[i] >> j & 1))
        paths[a] = sum(starts[a])
    f = p = q = 0
    for a in range(full+1):
        b = a ^ full
        f += paths[a]*paths[b]
        p += paths[a]*sum(x for i, x in enumerate(starts[b]) if w >> i & 1)
        q += paths[b]*sum(x for i, x in enumerate(ends[a]) if not (w >> i & 1))
    return paths[full], f, p, q


def port(out):
    assert all(reach(out, i) for i in range(len(out)))
    h, f, _, u = profile(out, (1 << (len(out)-1))-1)
    return h, f, u


def main():
    for u, ls, l, rs, r in DATA:
        left = apex(core(ls), l)
        h, _, observed = port(left)
        assert (h, observed) == (97, u)
        g, f, p, q = profile(core(rs), r)
        right = apex(core(rs), r)
        assert reach(right, 8)
        b = profile(right)[0]
        print(u, g, f, p, q, b)
        assert (h*g, h*p+2*u*f, h*b+2*u*(q+g)) == (31913,1533412,722157)
        for word, target, factor in [("1100", 19442231, 1), ("110010", 69341153, 7)]:
            n = len(word)+8
            ordinary = [x | (2**n-256) for x in core(rs)] + [
                2**n-(2 << i) for i in range(8, n)]
            tags = r+sum(int(bit) << (i+8) for i, bit in enumerate(word))
            k, m, v = port(apex(ordinary, tags))
            assert h*k+2*u*v == target and gcd(k,v) == 1
            prime = target//factor
            assert prime*factor == target
            assert all(prime % d for d in range(2, isqrt(prime)+1))
            assert gcd(k,m) == 1
            print(word, k, v, gcd(k,m), target)


if __name__ == "__main__":
    main()
