"""Exact joint-output stopping cylinders and all-later-width error bounds."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import comb
import argparse

from cubic_section_transfer import interlaced


def stops(width, weight, center, other_scale, other_center):
    size = 1 << width
    scale = 3**weight
    ratio = other_scale * pow(scale, -1, size) % size
    words = []
    for positions in combinations(range(width), weight):
        offset = sum((1 << pos)*3**(weight-i-1) for i,pos in enumerate(positions))
        word = sum(1 << pos for pos in positions)
        raw = size + center-offset
        if 0 <= raw < size:
            other = (other_center+ratio*(raw-center)) % size
            words.append((word,raw,other))

    bins = defaultdict(list)
    count = interlaced_at_stop = 0
    for (y,x,v),(yy,xx,vv) in combinations(words,2):
        d = y^yy
        key = d,x^xx
        for a,b,ax,bx,other_difference in bins[key]:
            # Each plane has three possible pairings. Retain its least XOR direction.
            if d > min(y^a,y^b) or max(a,b,y,yy) < size//2:
                continue
            if other_difference == v^vv:
                continue
            count += 1
            interlaced_at_stop += interlaced((a,b,y,yy)) and interlaced((ax,bx,x,xx))
        bins[key].append((y,yy,x,xx,v^vv))
    return count, interlaced_at_stop


def support_patterns(weight):
    patterns = {}
    for bits in range(weight,2*weight+1):
        full = (1 << bits)-1
        words = [x for x in range(full+1) if x.bit_count() == weight]
        count = 0
        for a,b,c in combinations(words,3):
            d = a^b^c
            count += d>c and d.bit_count()==weight and a|b|c|d==full
        if count:
            patterns[bits] = count
    return patterns


def tail_bound(last, weight):
    patterns = support_patterns(weight)
    first = sum(n*comb(last,v-1) for v,n in patterns.items())
    ratio = Fraction(last+1,4*(last+2-2*weight))
    return Fraction(24*first,4**(last+1))/(1-ratio)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('last',type=int,choices=range(14,21))
    args = parser.parse_args()
    sums = [Fraction(),Fraction()]
    for r in range(3,args.last+1):
        p = stops(r,2,2,27,14)
        q = stops(r,3,14,9,2)
        for i in range(2):
            sums[i] += Fraction(24*(p[i]-q[i]),4**r)
        if r>=5:
            assert sums[0] >= Fraction(3,64)
        print(r,p,q,*sums)
    tail = tail_bound(args.last,3)
    assert sums[0]-tail > Fraction(3,64)
    print('patterns',support_patterns(2),support_patterns(3))
    print('all later cumulative sums >=',sums[0]-tail)
