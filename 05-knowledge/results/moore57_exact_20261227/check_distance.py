"""Finite integer certificates for SEPARATION.md. Run with python3 -B."""
from fractions import Fraction

# Each row records a, b, the first and last support size, and the test on 2D.
TESTS = [
    (6, 1, 256, 623, 21150),
    (14, 1, 624, 1110, 21150),
    (22, 3, 1111, 1490, 21150),
    (28, 3, 1491, 1791, 21150),
    (33, 3, 1792, 2025, 21150),
    (36, 2, 2026, 2169, 21150),
    (38, 2, 2170, 2254, 21150),
    (39, 2, 2255, 2294, 21150),
    (40, 7, 2295, 2348, 21150),
    (39, 40, 2349, 2808, 16210),
    (46, 20, 2809, 2967, 16210),
]


def atoms():
    # Single edge. For fixed r,s the inequality is affine in 1/d and
    # 1/e, so the corners of the two allowed rectangles suffice.
    for r in range(6, 53):
        for s in range(r, 53):
            for extra in range(2):
                lo, hi = max(6, 57 + extra - s), max(6, 58 - extra - r)
                if lo <= r and hi <= s:
                    for d in {lo, r}:
                        for e in {hi, s}:
                            # den, sum(r/d), sum(r^2/d), count, scaled by de
                            yield (e + d, r*e+s*d, r*r*e+s*s*d, 2*d*e)
    # Paired low incidence. The weights are 1/5, 2/t, 1/u.
    for t in range(6, 53):
        for r in range(58-t, 53):
            for s in range(58-t, 53):
                for u in {5, s}:
                    x, y, z = t*u, 10*u, 5*t
                    yield (x+y+z, r*x+52*y+s*z,
                           r*r*x+52*52*y+s*s*z, 20*t*u)


def main():
    assert min(1 + d*(max(d, 57-d)-1) for d in range(5, 53)) == 256
    rows = list(atoms())
    print("Local tests per certificate (including multiplicities)", len(rows))
    print(" a   b   from    to    b*C     floor(lower bound on 2D)")
    previous = 255
    for a, b, lo, hi, target in TESTS:
        assert previous + 1 == lo
        previous = hi
        p, q = 10**10, 1
        for den, first, second, degree in rows:
            num = degree*b + second + (1-2*a)*first
            if num*q < den*p:
                p, q = num, den
        c = Fraction(p,q)
        def lower(m):
            rhs = (56-104*a)*m + (1-Fraction(1,53)-Fraction(1,14))*m*m
            return (m*c - rhs - a*a*(2968-m))/b
        floor = min(lower(lo), lower(hi)) // 1
        assert floor >= target
        assert min(lower(lo),lower(hi)) > target
        print(f"{a:2} {b:3} {lo:6} {hi:5} {str(c):>12} {floor:8}")
    assert previous == 2967
    ell = 6*2968-2*8105
    assert 2070*ell*2968 + 90*ell*(2968-ell) > 416*8105*2968
    print("Full support, necessary low count at D <= 8105", ell, "or more, excluded")
    assert 4160*2349 > 188*225*227
    assert 2*21150 == 188*225
    # If field rank <= 122, the squared minor is at least 71^(2(r-122)).
    for r in range(190, 2969, 2):
        assert 71**(2*(r-122))*3192**r > (14*3192+98*r)**r
    print("All even real ranks 190..2968 force rank >= 124 mod 71")
    assert 1378*56 == 154336//2
    assert 144*56 < 8106
    assert 144*56 + 41 < 8106
    print("Distance >= 8106 removed edges, >= 145 changed exterior tables")


if __name__ == "__main__":
    main()
