"""Check the golden trace identities and two exact paired primes. Needs PARI/GP."""
from math import comb, gcd
from subprocess import check_output
from chan_pak_primitive_port_growth import profile
from chan_pak_paired_central import validate


def plus(a, b):
    out = [0] * max(len(a), len(b))
    for v in a, b:
        for i, c in enumerate(v):
            out[i] += c
    return out


def times(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, c in enumerate(a):
        for j, d in enumerate(b):
            out[i+j] += c*d
    return out


def trace(m):
    a, b = [2], [0, 1]
    for _ in range(1, m):
        a, b = b, plus([0]+b, a)
    return b


def at(poly, x):
    return sum(c * x**i for i, c in enumerate(poly))


def square(m):
    d = 2*m - 1
    tilings = [comb(d-i, i) for i in range(m)]
    p = [0] * d
    for i, c in enumerate(tilings):
        p[d - 1 - 2*i] = c
    ell = trace(m)
    t = times(ell, ell)
    assert times(t, plus(t, [4])) == times([0, 0, 4, 0, 1], times(p, p))
    assert sum(tilings) == at(p, 1)
    return times(tilings, tilings), at(p, 1), at(p, 2)


def check():
    validate()
    assert profile([2, 12, 9, 1], 0)[:2] == (5, 32)
    assert trace(5) == [0, 5, 0, 5, 0, 1]
    for m in range(1, 52, 2):
        square(m)
    assert square(5)[1:] == (55, 1189)
    assert gcd(*square(7)[1:]) == 13
    for m, t, want in [(5, 2, 711177865069489), (7, 9, 381810708837665973176093)]:
        counts, _, _ = square(m)
        s = 4*m - 2 - 2*t
        b = t + 1
        n = 2629 * 5**b + 662336 * 2**(1+5*b+s)
        assert n == want
        assert check_output(['gp', '-q', '-f'], input=f'print(isprime({n}))\n', text=True).strip() == '1'
        for c, g, f, h, k in [(1, 1, 16, 2629, 41396), (7, 77, 1048, 239, 4424)]:
            pairs = set()
            for i in range(b + 1):
                for j in range(s + 1):
                    x, y = g*5**i, f*2**(5*i+j)
                    u, v = h*5**(b-i), k*2**(5*(b-i)+s-j)
                    assert gcd(x, 2*y) == gcd(u, 2*v) == 1
                    assert x*u + 2*y*v == c*n
                    pairs.add((x, y, u, v))
            assert len(pairs) == (b + 1)*(s + 1)
            print(c*n, 'tilings', counts[t], 'all words', comb(b+s, b), 'port pairs', len(pairs))


if __name__ == '__main__':
    check()
