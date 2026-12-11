"""Gram certificates for four Collatz codes Q((x-offset)/3**j), including zero.

python3 -B rational_mixed_kernel.py 10
All raw differences are included; output masks are the ordinary integers <2**width.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement
from sys import argv
from rational_carry import code, carry_gram, walsh_numerators


def groups(table, exponent, offset):
    size = len(table)
    by_state = defaultdict(list)
    for address, (word, endpoint) in enumerate(table):
        level = word.bit_count() - exponent
        residue = endpoint % (3 ** max(level, 0))
        high, low = divmod(3**exponent * address + offset, size)
        by_state[level, residue].append((word, endpoint, high, low))
    return by_state


def mixed_bins(left, right):
    bins = defaultdict(Counter)
    for (level, residue), rows in left.items():
        partners = right.get((level, residue), [])
        denominator = 3 ** max(level, 0)
        numerator = 3 ** max(-level, 0)
        for w, t, high, low in rows:
            for v, t2, high2, low2 in partners:
                carry = high2 - high + numerator * (t - t2) // denominator
                bins[w ^ v, low ^ low2][abs(carry)] += 1
    return bins


def gram(first, second, size):
    # Contract the carry alphabet once after accumulating integer products.
    coeff = Counter()
    for cell, left in first.items():
        for c, multiplicity in left.items():
            for d, other in second.get(cell, {}).items():
                coeff[min(c,d), max(c,d)] += multiplicity * other
    return sum((n * carry_gram(c,d) for (c,d), n in coeff.items()), Fraction(0)) / size**2


def check_walsh_involution():
    for h in range(2,8):
        size=2**h
        n=size//2
        bit=n//2
        for a,b in [(1,0),(3,2),(5,3),(7,1),(9,2)]:
            table=[code((a*x+b)%size,h)[0] for x in range(size)]
            coefficients=walsh_numerators(table)
            for i in range(n,size):
                for j in range(n,size):
                    label=(j^(n-1))*size+(i^bit)
                    negative=((a-1)//2 + bool(i&bit) + bool(j&bit))%2
                    assert coefficients[j*size+i] == (-1)**negative*coefficients[label]


def main(width):
    check_walsh_involution()
    size = 2**width
    table = [code(x,width) for x in range(size)]
    codes = [(0,0), (2,2), (3,14)]
    sections = [groups(table,j,k) for j,k in codes]

    @cache
    def cells(i,j):
        return mixed_bins(sections[i],sections[j])

    def pairing(i,j,k,l):
        return gram(cells(*sorted((i,j))),cells(*sorted((k,l))),size)

    for i,j in combinations_with_replacement(range(len(codes)),2):
        common = pairing(i,i,j,j)
        cross = pairing(i,j,i,j)
        total = common + 2*cross
        print(f'{codes[i]} {codes[j]} common={common} cross={cross} '
              f'coefficient={total} ({float(total):.9f})')


if __name__ == '__main__':
    width = int(argv[1]) if len(argv)>1 else 10
    if not 1 <= width <= 16:
        raise SystemExit('require a width from 1 through 16')
    main(width)
