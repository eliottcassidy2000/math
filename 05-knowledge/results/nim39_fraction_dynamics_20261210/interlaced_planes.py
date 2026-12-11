"""Count unmarked nondegenerate one-cut rectangles on either side of a section."""
import argparse
from collections import Counter
from fractions import Fraction


def parity(width):
    table = [0]
    for _ in range(width):
        m = len(table)
        lifted = [0]*(2*m)
        for x in range(m):
            lifted[2*x] = 2*table[x]
            lifted[2*x+1] = 1+2*table[(3*x+2) % m]
        table = lifted
    return table


def rectangles(table):
    n = len(table)
    total = 0
    cut = 2
    while cut < n:
        # At its first possible cut the short direction changes the top low bit.
        for a in range(cut//2):
            for b in range(cut//2, cut):
                seen = {}
                for hi in range(0,n,cut):
                    diff = table[hi+a] ^ table[hi+b]
                    previous = seen.get(diff,0)
                    total += previous
                    seen[diff] = previous+1
        cut *= 2
    return total


def cyclic_block():
    histogram = Counter()
    for marks in range(1 << 15):
        table = []
        for x in range(16):
            y = x
            for j in range(4):
                size = 1 << j
                mark_index = size-1 + (x % size)
                y ^= ((marks >> mark_index) & 1) << j
            table.append(y)
        raw = 0
        for step in range(16):
            bins = Counter(table[x] ^ table[(x+step) % 16] for x in range(16))
            raw += sum(v*v for v in bins.values())
        histogram[raw] += 1
    assert histogram == {1472:8192, 1600:16384, 1728:8192}
    print('four-bit cyclic block', sorted(histogram.items()))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('widths', nargs='+', type=int)
    parser.add_argument('--block', action='store_true')
    args = parser.parse_args()
    if args.block:
        cyclic_block()
    for h in args.widths:
        if h < 2 or h > 14:
            parser.error('choose widths from 2 through 14')
        q = parity(h)
        n = 1 << h
        for denominator, offset in ((1,0),(9,2),(27,14)):
            a = pow(denominator,-1,n)
            table = [q[a*(x-offset) % n] for x in range(n)]
            inverse = [0]*n
            for x,fx in enumerate(table):
                inverse[fx] = x
            raw, out = rectangles(table), rectangles(inverse)
            print(h,denominator,raw,out,Fraction(24*raw,n*n),
                  Fraction(24*out,n*n),flush=True)
