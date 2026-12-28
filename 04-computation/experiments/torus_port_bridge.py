"""Arithmetic replay for torus-port-bridge.md. No node or path enumeration."""
from fractions import Fraction
from itertools import product
from math import gcd

m = 1597**2
K = 7 * 27 * m
Q = 25366448111847648


def join(u, v):
    g, f, P, R = u
    h, l, Y, Z = v
    return g*h, f*l, P*l+g*Y, R*h+f*Z


def word(z):
    w = (1, 1, 0, 0)
    for i in range(8):
        q = (z >> i) & 1
        w = join(w, (1, 2, 1-q, q))
    return w


def switch():
    C = 65, 976, 206, 570
    D = 65, 976, 911, 0
    pairs = [(x, y) for x in range(256) for y in range(256)
             if 570+976*x == 65*y]
    assert pairs == [(15, 234)]
    A, B = join(C, word(15)), join(word(234), D)
    assert A[:2] == B[:2] and A[-1] == B[-1] == 15210
    assert join(C, word(14))[-1] != B[-1]
    assert join(word(235), D)[-1] != A[-1]
    assert gcd(A[1]*272*13, K) == gcd(26*65*23, K) == 1
    assert 272 % 13 == 12 and len({2**i % 13 for i in range(12)}) == 12
    print("selector blocks", A, B)
    for (g, f, P, _), lo, hi in [(A, 21, 22), (B, 65, 67)]:
        assert lo*f < 100*P < 100*(P+g) < hi*f
    # All 4096 layouts, including independent control of the interval endpoints.
    rows = [(1, 1, 0, 0)]
    for _ in range(12):
        rows = [join(r, w) for r in rows for w in (A, B)]
    assert len({(g, f, q) for g, f, _, q in rows}) == 1
    assert all(P+g < u[2] for (g, _, P, _), u in zip(rows, rows[1:]))
    print("distinct disjoint continued intervals at one Q*", len(rows))


def arithmetic():
    # Congruence tests on formal inputs, including nonunits in either coefficient.
    assert gcd(16*Q, m) == 1
    modes = set()
    for j, k in product((8, 12, 31), (8, 32, 8+1597, 32+1597, 11)):
        q = pow(Q, j, m)
        p = k*q % m
        x = ((p-8*q)*pow(3, -1, m)-3)*pow(16, -1, m) % m
        H = (3+16*x) % m
        a, c = (8*q-H) % m, 2*H % m
        assert (a+2*c-p) % m == 0 and gcd(gcd(a, 2*c), m) == 1
        modes.add((gcd(a, m), gcd(2*c, m)))
        for t in (0, 1, m-1):
            assert (a*(1-2*c*t)+2*c*(1+a*t)-p) % m == 0
    assert len(modes) == 5
    print("gcd pairs against square modulus", sorted(modes))
    for u in range(1, 7):
        assert any({s*u*x % 7 for x in (1, 2, -3)} == {1, 2, 4}
                   for s in (1, -1))
    assert Fraction(1, 17)+Fraction(1, 61) < Fraction(1, 4)
    for prime in (17, 61):
        assert all((d != 0 or (3*d+1) % prime) for d in range(prime))
    print("neutral step sign and sieve checks passed")


def translations():
    G, L, R = 65, 999424, 30420
    P = 607199, 829535
    one = (1, 2, 1, 0)
    a = join((65, 976, 206, 570), word(15))
    b = join(word(234), (65, 976, 911, 0))
    assert [join(join(one, w), one) for w in (a, b)] == [(G, L, p, R) for p in P]
    assert gcd(G*L, K) == 1 and gcd((L-G)*13, m) == 1
    assert gcd(P[1]-P[0], K) == 9
    # Test the polynomial identity at arbitrary auxiliary E coordinates,
    # never evaluating a node height. S and T are the common boundary data.
    def atom(i, E):
        return (G, L, P[i], R, G, 0, E[i])

    def full(u, v):
        g, f, p, q, s, t, e = u
        h, l, x, y, z, w, j = v
        return (*join(u[:4], v[:4]), g*z, t*h,
                h*e + g*j + p*(l-h-y) + s*(h-w))

    h, l, _, y, *_ = tail = (11, 174, 97, 72, 4, 8, 37)
    v = 49*l+13*(h+y)
    # Compute E data by composition on the frozen 65 profiles.
    def tagged_word(z, n=8):
        assert n > 0
        r = None
        for i in range(n):
            q = (z >> i) & 1
            letter = (1, 2, 1-q, q, 1-q, q, 0)
            r = letter if r is None else full(r, letter)
        return r

    assert tagged_word(1, 1) == (1, 2, 0, 1, 0, 1, 0)
    assert tagged_word(15)[5] == 1
    w0 = full((65, 976, 206, 570, 28, 52, 40), tagged_word(15))
    w1 = full(tagged_word(234), (65, 976, 911, 0, 65, 0, 846))
    assert w0 == (65, 249856, 53711, 15210, 65, 52, 50390)
    assert w1 == (65, 249856, 164879, 15210, 65, 0, 154674)
    dp, de = w1[2]-w0[2], w1[6]-w0[6]
    tag = tagged_word(0, 1)
    wrapped = [full(tag, full(w, tag)) for w in (w0, w1)]
    print('genuine wrapped E', wrapped[0][-1], wrapped[1][-1])
    assert wrapped[1][-1]-wrapped[0][-1] == 215504
    assert de == 104284 and gcd(dp,de) == 4 and gcd(dp,7*m)==1
    assert ((L-G)*de+(G+R-L)*dp)%1597==1200
    assert de%9 == 1
    # Fourteen fewer high-E neutral letters on the upper side.
    de_raw = de
    de -= 28
    assert gcd(K, dp) == 9 and de % 9 == 0
    assert ((L-G)*(de//9)+(G+R-L)*(dp//9)) % 1597 == 198
    # S of the prefix must be zero, otherwise T of W enters the difference.
    for last in [0, 1]:
        pre = tagged_word(last, 1)
        low, high = (full(pre, full(block, tail)) for block in [w0, w1])
        assert low[3] == high[3]
        delta = 62*(high[2]-low[2])-13*(high[6]-low[6])
        assert (delta == dp*v-13*de_raw*h) == bool(last)
    print("raw difference", dp, de_raw, "grid", gcd(dp, de_raw))
    print("compensated difference", dp, de, "unit test", 198)
    assert gcd(dp, de) == 576 and (dp//576, de//576) == (193, 181)
    lo = w0[2]+300*193+80
    hi = lo+20
    assert 2*w0[1] < 5*lo < 5*hi < 5*w0[1]//2
    assert G < 80 < 100 < 193
    print("primitive local direction", dp//576, de//576, "excluded band", lo, hi)
    # Simultaneous prefix prescriptions at singular and nonsingular target values.
    for k in (2, 3, 11):
        mod = 21*1597**k
        T, g, F = 2**200, G**37*23**6, w0[1]
        requested = 13*(de//9)*pow(dp//9, -1, mod)*g % mod
        for target in (0, 1, 1597, 23, mod-1):
            q = ((target-T*F*requested)*pow(13*g, -1, mod)
                 - T*(15210-F))*pow(G, -1, mod)-1
            vu = (target-13*(G*(1+q)+T*(15210-F))*g)*pow(T*F, -1, mod) % mod
            assert (dp*vu-13*de*g) % (9*mod) == 0
            assert ((L-G)*vu+13*(G+R-L)*g) % 1597
    print("prefix tests passed at powers 2, 3, 11")

    def effect(bits, E, tail):
        r = tail
        for bit in reversed(bits):
            r = full(atom(bit, E), r)
        return full((7, 191, 51, 34, 5, 3, 29), r)

    z = (L-G)*v+13*(G+R-L)*h
    for internal in [(10, 19), (-8, 473), (0, 0)]:
        ref = effect([0, 1]*6, internal, tail)
        for bits in product((0, 1), repeat=6):
            x = effect([bit for i in bits for bit in (i, 1-i)], internal, tail)
            assert x[:2] == ref[:2] and x[3:6] == ref[3:6]
            change = 62*(x[2]-ref[2])-13*(x[6]-ref[6])
            geometric = sum(bit*G**(2*i)*L**(10-2*i) for i, bit in enumerate(bits))
            assert change == 7*(P[1]-P[0])*z*geometric
    print("geometric difference identity", 3*2**6, "formal layouts")
    for modulus, sites, count in [(1597, 13, 1547), (m, 26, 2550407),
                                  (21*m, 30, 53555269)]:
        ratio = (G*pow(L, -1, modulus))**2 % modulus
        mask = (1 << modulus)-1
        x = 1
        for i in range(sites):
            u = pow(ratio, i, modulus)
            prev = x
            x |= ((x << u) & mask) | (x >> (modulus-u))
        assert prev.bit_count() == count and x == mask
        print("modulus, ratio, first full length, preceding size",
              modulus, ratio, sites, count)


def distance():
    # Exact Hamming certificate. Each comparison is inspected just once.
    rows = (2, 20, 9, 35, 77, 23, 47)

    def edits(order, mask, other):
        reversals = sum((rows[u] >> v) & 1 for i, v in enumerate(order)
                        for u in order[i+1:])
        contacts = sum(((mask >> v) ^ (other >> i)) & 1 for i, v in enumerate(order))
        return reversals+contacts

    assert 255-234 == 21 and 255-15 == 2*120
    lo = edits((4, 6, 3, 5, 0, 1, 2), 17, 21)
    hi = edits((4, 6, 2, 3, 5, 0, 1), 127, 120)
    assert (lo, hi) == (5, 7)
    p = (0, 3, 1, 2, 5, 4, 6)
    other = (2, 20, 33, 7, 45, 75, 31)
    cost = sum(((rows[p[i]] >> p[j]) ^ (other[i] >> j)) & 1
               for i in range(7) for j in range(i+1,7))
    cost += sum(((17 >> p[i]) ^ (33 >> i)) & 1 for i in range(7))
    assert cost == 3 and lo + hi + 14*cost == 54
    print("compensated flip budget", lo+hi+14*cost)
    print("arc reversals for the common tail", lo, hi, "total", lo+hi)


if __name__ == "__main__":
    switch()
    arithmetic()
    translations()
    distance()
