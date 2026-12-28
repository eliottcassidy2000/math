"""Finite integer bounds for the 15-star reconstruction theorem, no graph input."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb


@lru_cache(maxsize=None)
def upper(n, k, t, paths):
    """Independent k-subsets on n points, at most t digons and 'paths' paths."""
    if k == 0:
        return 1
    if 2*k > n + paths:
        return 0
    best = 0
    if paths:
        for length in range(n + 1):
            total = sum(
                comb(length - i + 1, i) * upper(n-length, k-i, t, paths-1)
                for i in range(min(k, (length+1)//2) + 1)
            )
            best = max(best, total)
    else:
        for length in range(2 if t else 3, n + 1):
            total = sum(
                (length * comb(length-i, i) // (length-i))
                * upper(n-length, k-i, t-(length == 2), 0)
                for i in range(min(k, length//2) + 1)
            )
            best = max(best, total)
    return best


def false_edges():
    scale = (53*56//2) * (52*51)
    choices = comb(53, 11)
    slacks = []
    for j in range(5):
        for t in range(24):
            val = upper(42+j, 11, t, 4-j)
            slacks.append((10994+4913*t+4750*j)*choices - scale*val)
    assert len(slacks) == 120 and min(slacks) >= 0
    bound = 10994 + F(4913*comb(52, 2)+4750*4*4*52, 52*51)
    print("Envelope cases", len(slacks), "minimum slack", min(slacks))
    print("Mean upper bound", bound, "floor", int(bound))
    return bound


def stall():
    assert min(1+d*(max(d, 57-d)-1) for d in range(16, 42)) == 641
    tuples = [(r, s, d, e) for r in range(16, 42) for s in range(57-r, 42)
              for d in range(57-s, r+1) for e in range(57-r, s+1)]
    print("Local edge configurations", len(tuples))
    print("m range | a b | C | floor of bound on D at left and right")
    bounds = []
    start = 641
    for stop, a, b in [(1300, 12, 1), (1700, 22, 10), (2050, 30, 10),
                       (2280, 34, 10), (2352, 36, 10)]:
        p = [r*r+(1-2*a)*r for r in range(42)]
        c = min(F(e*p[r]+d*p[s]+2*b*d*e, d+e) for r, s, d, e in tuples)
        pair = []
        for m in [start, stop]:
            cap = (56-82*a)*m + F(17, 24)*m*m + a*a*(2352-m)
            pair.append((m*c-cap)//(2*b))
        print(start, stop, "|", a, b, "|", c, "|", *pair)
        bounds.extend(pair)
        start = stop
    return min(bounds)


if __name__ == "__main__":
    mean, threshold = false_edges(), stall()
    print("Lower bound on stall", threshold)
    assert threshold >= 18750 and mean < F(4, 5)*threshold
    print("Success proportion at least", 1-mean/threshold)
    print("Extra tables", comb(53, 2)-comb(42, 2), "remaining", comb(42, 2))
