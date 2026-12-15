"""Rational certificate for the adjacent-fold entropy loss (standard library)."""
from fractions import Fraction as F
from itertools import product
from math import log2
from random import Random

HALF = F(1, 2)


def cover(box):
    """Bisect only when a rational lower bound on the box does not suffice."""
    lo = [a for a, b in box]
    hi = [b for a, b in box]
    p, u, v = hi
    upper = ((HALF+p)*((HALF+u)-(HALF-v)*(HALF-u))
             / ((HALF-p)+(HALF+p)*(HALF+u)))
    z = max(0, HALF-upper)
    if 33*lo[0]**2 + 50*lo[1]**2 + 17*lo[2]**2 + 50*z*z >= 2:
        return 1
    assert min(b-a for a, b in box) >= F(1, 4096)
    j = max(range(3), key=lambda i: (hi[i]-lo[i])*[3, 4, 2][i])
    m = (lo[j]+hi[j])/2
    return sum(cover(box[:j]+[(a, b)]+box[j+1:])
               for a, b in [(lo[j], m), (m, hi[j])])


def trace(word, d, cap):
    rows = [word]
    for _ in range(d):
        prev = rows[-1]
        rows.append([abs(x-y) for x, y in zip(prev, prev[1:])])
    off = {}
    negative = {}
    for i in range(len(word)-d):
        x, a, b = 2*word[i]+1, 0, cap+1
        vol = F(b)
        for t in range(d):
            y = rows[t][i+1]
            q = F(max(0, min(b, y)-a), b-a)
            neg = x < 2*y
            off[i, t] = abs(q-HALF)
            negative[i, t] = neg
            vol *= q if neg else 1-q
            x = abs(x-2*y)
            if neg:
                a, b = max(y-b, 0), y-a
            else:
                a, b = max(a-y, 0), b-y
            assert 2*a < x < 2*b and vol == b-a
        value = rows[d][i]
        for t in reversed(range(d)):
            value = rows[t][i+1] + (-value if negative[i, t] else value)
        assert value == word[i]
    switches = proper = 0
    for i in range(1, len(word)-d):
        for t in range(1, d-2):
            if negative[i, t] and not negative[i, t+1]:
                switches += 1
                a, p, u, v = [off[i-1, j] for j in range(t-1, t+3)]
                y, z = off[i, t], off[i, t+1]
                if max(a, p, u, v, off[i, t-1], y, z) < HALF:
                    proper += 1
                    assert 33*p*p + 50*u*u + 17*v*v + 50*z*z >= 2
    assert sum(x*x for x in off.values())*50 >= switches
    return switches, proper


def main():
    print("rational boxes", cover([(0, HALF)]*3))
    tests = switches = proper = 0
    for word in product(range(3), repeat=8):
        m, r = trace(word, 5, 2)
        tests += 1
        switches += m
        proper += r
    rng = Random(183)
    for _ in range(1500):
        cap = rng.randrange(10, 8000)
        word = [rng.randrange(cap+1) for _ in range(18)]
        m, r = trace(word, 9, cap)
        tests += 1
        switches += m
        proper += r
    print("tapes / switches / all proper", tests, switches, proper)
    assert 43**43 * 57**57 * 2**99 > 100**100
    print("binary entropy at 0.43", -0.43*log2(0.43)-0.57*log2(0.57))
    assert (2*215/1000/50) > 0.694*(0.101+0.010)**2


if __name__ == "__main__":
    main()
