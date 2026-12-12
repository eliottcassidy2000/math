"""Count prefix planes with identical continuing Collatz maps and a failed rival."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from operator import xor
from functools import reduce


def sections(width, scale, center):
    result = []
    for prefix in range(1 << width):
        numerator = prefix-center
        word = 0
        for bit in range(width):
            odd = numerator & 1
            word |= odd << bit
            numerator = ((3*numerator+scale) if odd else numerator)//2
        slope = Fraction(3**word.bit_count(), scale)
        endpoint = Fraction(numerator, scale)
        result.append((word, slope, endpoint))
    return result


def interlaced(plane):
    directions = [plane[0] ^ y for y in plane[1:]]
    return all(u.bit_length() >= (v & -v).bit_length()
               for u in directions for v in directions if u != v)


def census(first, rival, width):
    groups = defaultdict(list)
    for x, (_, slope, endpoint) in enumerate(first):
        groups[slope, endpoint].append(x)
    all_locked = interlocked = 0
    by_state = Counter()
    native_examples = []
    for state, members in groups.items():
        pairs = defaultdict(list)
        for x, y in combinations(members, 2):
            direction = x ^ y
            key = direction, first[x][0] ^ first[y][0]
            for a, b in pairs[key]:
                # Every plane has three directions and is emitted at its smallest.
                if min(x^a, x^b) < direction:
                    continue
                plane = (a,b,x,y)
                if not reduce(xor, (rival[v][0] for v in plane)):
                    continue
                all_locked += 1
                if not interlaced(plane) or not interlaced([first[v][0] for v in plane]):
                    continue
                interlocked += 1
                by_state[state] += 1
                if width == 6 and state == (1,1):
                    native_examples.append(tuple(sorted(plane)))
            pairs[key].append((x,y))
    return all_locked, interlocked, by_state[1,1], sorted(native_examples)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('first', type=int)
    parser.add_argument('last', type=int)
    args = parser.parse_args()
    if not 2 <= args.first <= args.last <= 13:
        parser.error('choose widths from 2 through 13')
    for h in range(args.first, args.last+1):
        f2, f3 = sections(h,9,2), sections(h,27,14)
        print(h, census(f2,f3,h), census(f3,f2,h), flush=True)
