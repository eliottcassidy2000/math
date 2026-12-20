"""Rigorous finite bounds for the signed NAF inverse-branch matrices."""
from math import isqrt

Q = 10**30
GRID = 512
SLOPE = 16


def check(ok, *where):
    if not ok:
        raise AssertionError(where)


def product(x, y):
    a, b = x
    c, d = y
    z = (a*c, a*d, b*c, b*d)
    return min(z) // Q, -(-max(z) // Q)


def fraction(num, den):
    return num * Q // den, -(-num * Q // den)


def cosines(n):
    # Intervals for cos(pi*j/n), from both signs of the half-angle formula.
    vals = [(Q, Q), (-Q, -Q)]
    while len(vals) < n + 1:
        new = []
        for lo, hi in vals:
            a = isqrt((Q + lo) * Q // 2)
            b = min(Q, isqrt((Q + hi) * Q // 2) + 1)
            new.append((a, b))
        vals = new + [(-b, -a) for a, b in reversed(new[:-1])]
    check(len(vals) == n + 1)
    return vals


def upper_length(u, v):
    a = max(abs(u[0]), abs(u[1]))
    b = max(abs(v[0]), abs(v[1]))
    return isqrt(a*a + b*b) + 1


def run():
    levels = [cosines(GRID << j) for j in range(7)]
    invroot2 = levels[0][GRID // 4]
    best3 = best6 = 0
    for j in range(-SLOPE, SLOPE + 1):
        den = SLOPE**2 + j**2
        start = (fraction(SLOPE**2 - j**2, den), fraction(2 * j * SLOPE, den))
        for i in range(GRID + 1):
            row = [(i, *start)]
            for depth in range(1, 7):
                nxt = []
                for pos, u, v in row:
                    low, high = product(invroot2, u)
                    left = pos
                    right = pos + (GRID << (depth - 1))
                    nxt.append((left, (low-v[1], high-v[0]), product(levels[depth][left], u)))
                    nxt.append((right, (low+v[0], high+v[1]), product(levels[depth][right], u)))
                row = nxt
                if depth == 3:
                    best3 = max(best3, max(upper_length(u, v) for _, u, v in row))
            best6 = max(best6, sum(upper_length(u, v) for _, u, v in row))
    check(best3 * 100 < 168 * Q)
    check(best6 * 1000 < 893 * Q * 64)
    print("3-step maximum on grid < 1.68; 6-step maximum grid mean < 0.893")
    from fractions import Fraction as F
    check((F(168,100) + F(44,7*1024)) * F(512,511) < F(7,4))
    check((F(893,1000) + F(22,7*1024)) * F(512,511) < F(9,10))
    print("Uniform bounds 7/4 and 9/10")


if __name__ == "__main__":
    run()
