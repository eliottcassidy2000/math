"""Count planar tournament classes by cyclic-triangle deficit and automorphism order."""
import argparse
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, product
from math import comb


def odd_divisors(n):
    return [d for d in range(1,n+1,2) if n % d == 0]


@cache
def sheet_counts(n):
    # Trace the centered score around the marked projective circle.
    states = range(1-n,n,2)
    parity_cost = int(n % 2 == 0)
    result = Counter()
    for start in states:
        paths = Counter({(start,0,0):1})
        for _ in range(n):
            new = Counter()
            for (height,reflections,cost),mult in paths.items():
                cost += height*height-parity_cost
                new[-height,reflections^1,cost] += mult
                if height-2 >= 1-n:
                    new[height-2,reflections,cost] += mult
            paths = new
        for (height,reflections,cost),mult in paths.items():
            if height == start and reflections:
                assert cost % 8 == 0
                result[cost//8] += mult
    assert sum(result.values()) == 2**(n-1)
    return result


@cache
def primitive_counts(n):
    counts = sheet_counts(n).copy()
    for repeat in odd_divisors(n)[1:]:
        for gap,mult in primitive_counts(n//repeat).items():
            counts[repeat*gap] -= mult
    assert all(v>=0 for v in counts.values())
    return +counts


def classes(n):
    counts = Counter()
    for order in odd_divisors(n):
        period = n//order
        for gap,mult in primitive_counts(period).items():
            assert mult % period == 0
            counts[order*gap,order] += mult//period
    return counts


def direct(n):
    counts = Counter()
    examples = defaultdict(list)
    for tail in product((0,1),repeat=n-1):
        sign = (0,)+tail
        next_sign = sign[1:]+(1,)
        word = tuple(int(a!=b) for a,b in zip(sign,next_sign))
        rotations = [word[i:]+word[:i] for i in range(n)]
        if word != min(rotations):
            continue
        arrows = [[i!=j and ((i<j)==(sign[i]==sign[j])) for j in range(n)]
                  for i in range(n)]
        transitive = sum(not (arrows[a][b]==arrows[b][c]==arrows[c][a])
                         for a,b,c in combinations(range(n),3))
        cycles = comb(n,3)-transitive
        maximum = n*(n*n-(4 if n%2==0 else 1))//24
        key = maximum-cycles,rotations.count(word)
        counts[key] += 1
        examples[key].append(''.join(map(str,word)))
    return counts,examples


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('last',nargs='?',default=9,type=int,choices=range(1,17))
    opts = parser.parse_args()
    for n in range(1,opts.last+1):
        formula = classes(n)
        actual, examples = direct(n)
        assert formula==actual
        collisions = sorted((k,v) for k,v in examples.items() if len(v)>1)
        print(n,'classes',sum(actual.values()),'first repeated cell',collisions[:1])
