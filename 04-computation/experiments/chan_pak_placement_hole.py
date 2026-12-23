"""Finite arithmetic for the third placement and the forbidden interval."""
from fractions import Fraction as F
from math import gcd, lcm
from chan_pak_adaptive_gap import C, ONE, chain, concat, covers, letter


def order(mod):
    acc = 5
    for j in range(1, mod):
        if acc == 1:
            return j
        acc = acc*5 % mod
    raise AssertionError(mod)


def check():
    assert all((g, f) == (5, 32) and u < 32 and
               (u == 0 if i == 0 else u > 0 and 27-v >= 5)
               for i, (g, f, u, v, *_) in enumerate(C))
    rows = []
    for i, (_, _, u, v, *_) in enumerate(C[1:], 1):
        for m in range(2):
            c = (u & -u)*5**m
            if (27*c-u) % 32 == 0:
                rows.append((i, m, c*(27-v), c*(32-v)))
    assert rows == [(2, 1, 25, 50), (3, 0, 48, 68), (5, 1, 130, 180),
                    (6, 0, 176, 256), (6, 1, 880, 1280),
                    (14, 0, 40, 50), (15, 0, 27, 32)]
    digits = {a[2]: a[3] for a in C}
    assert digits.keys().isdisjoint({23, 25, 10, 26})
    assert {u: v for u, v in digits.items() if u % 16 == 6} == {6: 18, 22: 7}
    u, v, _ = covers()
    beta = 17560*v
    A = 809*u + beta
    assert (A//gcd(A, beta)) % (11579*529129) == 0
    orders = tuple(map(order, (11579, 529129)))
    assert orders == (5789, 132282) and lcm(*orders) == 765780498
    print("Final tiles and orders", rows, orders)

    tests = 0
    for mask in range(1, 16):
        for j in range(1, 7):
            for y in range(2**j):
                L = concat([C[mask], chain(y, j)])
                g, f, t, q, *_ = L
                r = int(f"{(t*pow(g,-1,2**j)) % 2**j:0{j}b}"[::-1], 2)
                for b in (3, 7, 15):
                    original = concat([L, letter(6, 0, 15)] + [ONE[0]]*b)
                    other = concat([L, ONE[1], C[14]] + [ONE[0]]*(b+1))
                    assert original[:3] == other[:3]
                    assert other[4] == 0
                    U = 2**(b+7)*(1-F(other[3], other[1]))
                    assert U == 45 + 5*(1-F(q, f))
                    assert 5*r <= (U-45)*2**j <= 5*(r+1)
                    tests += 1
    print("Third placements", tests)


if __name__ == "__main__":
    check()

