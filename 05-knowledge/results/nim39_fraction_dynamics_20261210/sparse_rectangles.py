"""Exact finite or complete rectangle survival from the high-offset histogram."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import comb


@lru_cache(None)
def collision(shift, bits):
    if bits is None:
        if shift.denominator != 1:
            return Fraction(0)
        a = abs(int(shift))
        if a <= 1:
            return Fraction(1, 2*a+1)
        half_bits = None
    else:
        n = 1 << bits
        a = (shift.numerator * pow(shift.denominator, -1, n)) % n
        if bits <= 1 or a == 0:
            return Fraction(1)
        half_bits = bits-1
    if a % 2 == 0:
        return collision(Fraction(a//2), half_bits)
    return (collision(Fraction(a//2), half_bits) + collision(Fraction(a//2+1), half_bits))/4


def sections(width, weight, scale, offset):
    n = 1 << width
    slope = Fraction(scale, 3**weight)
    p, d = slope.as_integer_ratio()
    inverse = pow(d, -1, n)
    counts = Counter()
    for inds in combinations(range(width), weight):
        a = 0
        for i in inds:
            a = 3*a+(1 << i)
        numer = offset*d-p*a
        low = (numer*inverse) % n
        counts[Fraction((numer-d*low)//n, d)] += 1
    return counts


def survival(counts, bits=None):
    size = sum(counts.values())
    return sum(a*b*collision(x-y,bits)
               for x,a in counts.items() for y,b in counts.items()) / size**2


if __name__ == '__main__':
    for width in range(5, 9):
        n = 1 << width
        size = comb(width, 2)
        rows = [sections(width, 2, 9, b) for b in range(n)]
        for bits in (2, 3, None):
            values = [survival(row,bits) for row in rows]
            best = 1-Fraction(2*(size-1),size**2)*(1-collision(Fraction(1),bits))
            assert max(values) == best
            assert {i for i,v in enumerate(values) if v == best} == set(range(5)) | set(range(7*n//8,n))
        print('width',width,'optimum for complete upper words',best)
    for m in (1,2,3):
        for scale in (1,3,9,27):
            actual = survival(sections(48,m,scale,2))
            print('bits',48,'weight',m,'inverse scale',scale,'complete survival',actual)
