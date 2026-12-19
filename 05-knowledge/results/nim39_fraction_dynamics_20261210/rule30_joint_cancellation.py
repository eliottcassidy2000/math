"""Binary polynomial tests of the shared denominator budget and plateau costs."""
from itertools import product
from math import inf


def deg(x):
    return x.bit_length() - 1 if x else -inf


def mul(a, b):
    v = 0
    while b:
        v ^= a << ((b & -b).bit_length() - 1)
        b &= b - 1
    return v


def gcd(a, b):
    while b:
        if a.bit_length() < b.bit_length():
            a, b = b, a
        else:
            a ^= b << (a.bit_length() - b.bit_length())
    return a


def costs(u, v, s):
    p = u ^ (u << 1)
    f = mul(p ^ (v << 1), p ^ (v << 1))
    w = mul(p, v)
    sv = mul(s, v)
    r = mul(s, s)
    H = max(deg(s), deg(p), 1 + deg(v))
    losses = finite = 0
    base = []
    for gamma in (1, 3, 9, 33):
        a = f ^ mul(gamma, w)
        b = mul(gamma, sv)
        g = gcd(gcd(a, b), r)
        h = max(deg(a), deg(b), deg(r))
        losses += max(0, 2 * H - h)
        finite += deg(g)
        eps = gcd(gcd(b, r), mul(g, 3)) == g
        base.append(max(deg(a), deg(b)-1, deg(r)-1) - deg(g) + int(eps))
    assert losses <= H - deg(s) + 1
    assert finite <= deg(s) + 15
    assert sum(base) >= 7 * H - 20
    return base


def main():
    total = 0
    for u, v, s in product(range(1, 64, 2), range(1, 64, 2), range(1, 128, 2)):
        if gcd(gcd(u, v), s) == 1:
            costs(u, v, s)
            total += 1
    print(total, "primitive triples")
    print("constant center", costs(1, 1, 3))
    # A cancellation collision at 1+z, with a simple zero of V.
    print("exception at 1+z", costs(1, 3, 5))


if __name__ == "__main__":
    main()
