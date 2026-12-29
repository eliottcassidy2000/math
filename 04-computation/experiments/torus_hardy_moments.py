"""Finite checks for research/torus-hardy-moments.md and its companion notes.

Run python3 -B 04-computation/experiments/torus_hardy_moments.py
from the repository root. All gates use inherited rational enclosures.
"""
from fractions import Fraction as Q
from math import isqrt
from torus_cassidy_constant import angle, grid, disk


def r2(n):
    """Signed ordered count for n>0, by the sum of two squares theorem."""
    assert n > 0
    while n % 2 == 0:
        n //= 2
    p, count = 3, 4
    while p*p <= n:
        t = 0
        while n % p == 0:
            n //= p
            t += 1
        if p % 4 == 1:
            count *= t+1
        elif t % 2:
            return 0
        p += 2
    if n == 1:
        return count
    return 2*count if n % 4 == 1 else 0


def coeff(n):
    return sum(sign*r2(n//q) for sign, q in
               ((1, 1), (-1, 80), (-1, 2000), (1, 160000)) if n % q == 0)


def harmonics():
    # Independent enumeration, including absent norms and nontrivial shells.
    bound = 5000
    direct = [0]*(bound+1)
    span = range(-isqrt(bound), isqrt(bound)+1)
    for a in span:
        for b in span:
            if a*a+b*b <= bound:
                direct[a*a+b*b] += 1
    for m in range(1, bound+1):
        assert r2(m) == direct[m]
        assert coeff(400**2*m) == 0
    # A single factor alone leaves overlapping modes.
    assert r2(160000)-r2(2000) == 4 and r2(160000)-r2(80) == 12
    print("direct shells and 400-squared cancellations through m =", bound)
    survivors = []
    for k in range(1, 2001):
        if k % 400 == 0:
            assert all(coeff((k*z)**2) == 0 for z in range(1, 26))
            survivors.append(k)
        else:
            ell = k if k % 16 == 0 else 25*k
            assert ell % k == 0 and coeff(ell**2) != 0
    assert survivors == list(range(400, 2001, 400))
    print("no witness among multipliers 1..25, for k through 2000", survivors)
    # A shared phase is not an independent phase. At one low frequency
    # higher mixed correlations can survive although the covariance is 0.
    assert coeff(199**2)*coeff(201**2)*coeff(1) != 0
    assert 199+201 == 400


def exponents():
    def A(k, l):
        return k/(2*k+2), (k+l+1)/(2*k+2)

    def B(k, l):
        return l-Q(1, 2), k+Q(1, 2)

    assert B(*A(*B(*A(Q(1, 6), Q(2, 3))))) == (Q(2, 9), Q(11, 18))
    first = B(Q(4742, 38463), Q(35731, 51284))
    second = B(Q(18, 199), Q(593, 796))
    w = Q(1961613, 3487744)
    k, l = (w*x+(1-w)*y for x, y in zip(first, second))
    assert 2*l-k == 1 and 2/k == Q(871936, 94971) > 9
    print("exponent pair and b", k, l, 2/k)
    for theta, expected in ((Q(131, 416), Q(262, 27)),
                            (Q(209, 670), Q(836, 83))):
        d = theta-Q(1, 4)
        assert 2+1/(2*d) == expected < 11
        loss = max(Q(0), 8*d-Q(1, 2))
        assert loss == (Q(1, 52) if expected < 10 else 0)
        print("pointwise input, upper order, tenth moment excess", theta, expected, loss)


def chain():
    dl, dh, (accept, z, other) = angle()

    def gates(j):
        return accept(j, z), accept(j, other)

    assert 20**4 == 80*2000 == 400**2 and 20**3 == 8000
    assert gates(2059) == (True, True) and gates(6203) == (True, False)
    print("root, depth, index, gates, floor, 160000 times filter")
    for j in (327, 2059, 6203, 18532, 18533):
        endpoint = None
        for depth in range(2):
            i = j*8000**depth
            v = []
            for t in (1, 80, 2000, 160000):
                n = grid(i, dl, t)
                assert n == grid(i, dh, t) == grid(j, dl, t*160000**depth)
                v.append(n)
            if endpoint is not None:
                assert endpoint == v[0]
            endpoint = v[-1]
            counts = list(map(disk, v))
            result = sum(c*y for c, y in zip((160000, -2000, -80, 1), counts))
            assert result == (2000*(80*counts[0]-counts[1])
                              - (80*counts[2]-counts[3]))
            print(j, depth, i, gates(i), v[0], result)
    # Find a simultaneous two-depth return, without assuming inheritance.
    j = next(i for i in range(327, 200000) if all(gates(i)) and all(gates(8000*i)))
    assert j == 18532 and all(gates(j+1)) and not any(gates(8000*(j+1)))
    print("first shared root with shared child starting at 327", j, 8000*j)


if __name__ == "__main__":
    harmonics()
    exponents()
    chain()
