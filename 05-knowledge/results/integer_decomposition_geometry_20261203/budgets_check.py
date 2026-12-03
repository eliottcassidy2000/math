"""Verify simplex initial obstructions, mixed-radix histograms and simultaneous Platonic trades."""
from collections import Counter
from fractions import Fraction
from math import comb, lcm


def simplex(d, j):
    return comb(d+j, j)


def costs(coins, bound):
    distance = [0]
    for n in range(1, bound+1):
        distance.append(1+min(distance[n-c] for c in coins if c <= n))
    return distance


def first_failures():
    for d in range(4, 151):
        first = {4:29, 5:38}.get(d, 4*d+3)
        j = 0
        coins = []
        while simplex(d,j) <= first:
            coins.append(simplex(d,j))
            j += 1
        ds = costs(coins, first)
        assert max(ds[:-1]) <= d+2 and ds[-1] == d+3
    print('First failures of d+2 through dimension 150: 29, 38, then 4d+3.')


def mixed_radix_tests():
    for d, m in [(2,1),(3,1),(4,2),(5,1),(6,3),(7,1),(8,2),
                 (9,1),(10,2),(12,4),(18,3),(24,3)]:
        assert d % lcm(*range(1,m+1)) == 0
        coins = [simplex(d,j) for j in range(m+2)]
        ds = costs(coins[:-1], coins[-1]-1)
        histogram = {0:1}
        for j in range(1,m+1):
            new = Counter()
            for current, count in histogram.items():
                for digit in range(1+d//j):
                    new[current+digit] += count
            histogram = new
        base = coins[m]
        maximum = sum(d//j for j in range(1,m+1))
        assert Counter(ds[:base]) == histogram
        assert ds[base-1] == maximum and histogram[maximum] == 1
        top = maximum + d//(m+1)
        assert max(ds) == top
        assert ds.index(top) == (coins[-1]//base)*base-1
        assert all(ds[i] + ds[base-1-i] == maximum for i in range(base))
    for d,m in [(6,3),(12,4),(24,4),(60,6),(420,7),(2520,10)]:
        assert d % lcm(*range(1,m+1)) == 0
        total = sum(d//j for j in range(1,m+1))
        assert total == d * sum(Fraction(1,j) for j in range(1,m+1))
        print(f'd={d}, m={m}: {simplex(d,m)-1} costs {total}.')


def platonic_tests():
    coeffs = [(4,1),(6,4),(8,6),(12,15),(20,27)]
    def sizes(n):
        return [n+(v-2)*comb(n,2)+volume*comb(n,3) for v,volume in coeffs]
    def tetra(n):
        return comb(n+2,3) if n > 0 else 0
    for n in range(101):
        t,o,c,i,d = sizes(n)
        assert i == 8*o-5*t-2*c and d == 12*o-9*t-2*c
        for value,(v,volume) in zip(sizes(n),coeffs):
            assert value == tetra(n)+(v-4)*tetra(n-1)+(volume-v+3)*tetra(n-2)
    for index, target, minimum in [(0,17,5),(1,17,7),(2,23,9),(3,95,15),(4,79,22)]:
        denoms = []
        n = 1
        while sizes(n)[index] <= target:
            denoms.append(sizes(n)[index])
            n += 1
        assert costs(denoms,target)[-1] == minimum
    print('All five shared-index transfers and their five lower-bound witnesses verified.')


if __name__ == '__main__':
    first_failures()
    mixed_radix_tests()
    platonic_tests()
