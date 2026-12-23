"""Finite inputs for the golden two-chart (5,32) transfer."""
from fractions import Fraction as F
from math import gcd
from chan_pak_prescribed_answer import counts, strong
from chan_pak_independent_questions import apex
from chan_pak_prescribed_partner_density import binary, transpose


def cost(x):
    if not x:
        return 0
    q, i = divmod(x, 2)
    return cost(q) + (1 - i) * (q + (q & 1))


def verify():
    A, D = 2629, 662336
    for block, pair in (([2, 12, 9, 1], (5, 32)),
                        ([6, 60, 56, 49, 33, 1], (23, 296))):
        assert strong(block) and counts(block)[:2] == pair
    for t in range(1, 11):
        for j in [0, 2]:
            a, b = A*5**t*23**j, 2*D*32**t*296**j
            assert gcd(a, b) == 1 and 16*(a+b) < 18*b
    for r in [F(0), F(1, 1000)]:
        ratio = ((F(37, 32)**2) + r*F(23, 256)**2) / (1+r)
        assert F(9, 7) < ratio < F(14, 9)
    assert F(5*A, 64*D) < F(1, 1000)
    assert F(14, 9) < F(25, 16)
    seen = 0
    for x in range(2, 1 << 11, 2):
        if x & (x >> 1):
            continue
        n = x.bit_length()-1
        y = F(x, 2**n)
        assert 1 <= y <= F(4, 3) and (y <= F(7, 6) or y >= F(5, 4))
        core = list(transpose(apex(binary(1+x))))
        h, _, ports = counts(core)
        assert strong(core) and h == 1 + cost(x) and ports[-1] == 1+x
        diff = x - cost(x)
        assert (diff == 0) == (x & (x - 1) == 0)
        for s in range(1, 10):
            assert diff == (x << s) - cost(x << s)
        seen += 1
    print("golden apex ports, shifts, profiles and phases passed", seen)


if __name__ == "__main__":
    verify()
