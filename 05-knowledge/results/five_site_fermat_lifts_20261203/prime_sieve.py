"""Exact arithmetic prerequisites for the positive five-row switches through a million."""
from collections import defaultdict
from itertools import combinations_with_replacement, product
from math import comb, isqrt


def row(j):
    return comb(j+1, 3)


def jump(j):
    return comb(j+1, 2)


def sieve(max_height):
    indices = range(2, next(j for j in range(2,max_height+3) if row(j) > max_height))
    pairs = defaultdict(list)
    for a,b in combinations_with_replacement(indices, 2):
        if row(a)+row(b) <= max_height:
            pairs[jump(a)+jump(b)].append((a,b))

    balanced, three, four = set(), set(), set()
    def record(bases, height):
        if height <= max_height:
            bases.add(height)

    # Two up, two down. Lower indices of decreasing slots are c+1,d+1.
    for total, increasing in pairs.items():
        for c,d in pairs.get(total-1, ()):
            for a,b in increasing:
                record(balanced, row(a)+row(b)+row(c+1)+row(d+1))
    for j in indices:
        # Two up, one down or the reverse.
        for a,b in pairs.get(jump(j)+1, ()):
            record(three, row(a)+row(b)+row(j+1))
        for c,d in pairs.get(jump(j)-1, ()):
            record(three, row(j)+row(c+1)+row(d+1))
        # Three up, one down or the reverse.
        for i in indices:
            for a,b in pairs.get(jump(j)+1-jump(i), ()):
                record(four, row(a)+row(b)+row(i)+row(j+1))
            for c,d in pairs.get(jump(j)-1-jump(i), ()):
                record(four, row(j)+row(c+1)+row(d+1)+row(i+1))

    length = (max_height+8)//8
    cutoff = (1 << (max_height+1))-1
    def pack(values):
        bits = bytearray(length)
        for n in values:
            bits[n//8] |= 1 << (n%8)
        return int.from_bytes(bits, 'little')
    def add_filler(bits):
        result = 0
        for j in indices:
            result |= bits << row(j)
        return result & cutoff

    absolute = 1
    for _ in range(5):
        absolute = add_filler(absolute)
    balanced_bits = add_filler(pack(balanced))
    general = balanced_bits | add_filler(pack(four) | add_filler(pack(three)))
    return [bits.to_bytes(length,'little') for bits in (absolute, balanced_bits, general)]


def contains(bits,n):
    return bool(bits[n//8] & (1 << (n%8)))


def small_crosscheck():
    limit = 260
    absbits, balbits, genbits = sieve(limit)
    absolute, balanced, general = set(),set(),set()
    indices = range(2, next(j for j in range(2,20) if row(j)>limit))
    directions = [d for d in product((-1,0,1), repeat=5) if 0 in d]
    for source in combinations_with_replacement(indices, 5):
        n = sum(row(j) for j in source)
        if n>limit:
            continue
        absolute.add(n)
        for d in directions:
            dest = [i+k for i,k in zip(source,d)]
            if min(dest)>=2 and sum(row(j) for j in dest)==n+1:
                general.add(n)
                if d.count(-1)==d.count(1)==2:
                    balanced.add(n)
    for actual, bits in ((absolute,absbits),(balanced,balbits),(general,genbits)):
        assert actual == {n for n in range(limit+1) if contains(bits,n)}


if __name__ == '__main__':
    small_crosscheck()
    bound = 1_000_000
    absbits, balbits, genbits = sieve((7*bound+1)//2)
    prime = bytearray([1])*(bound+1)
    for q in range(2,isqrt(bound)+1):
        if prime[q]:
            prime[q*q::q] = bytes((bound-q*q)//q+1)
    primes = [q for q in range(3,bound+1,2) if prime[q]]
    def starts(q):
        return (q-1)//2, (7*q-1)//2
    absolute_failures = [q for q in primes if
                         not all(contains(absbits,n+i) for n in starts(q) for i in (0,1))]
    print('ordinary five-positive test misses', absolute_failures)
    for cutoff in (1000,10000,100000,bound):
        possible = [q for q in primes if q <= cutoff and q not in {3,5,7,19}]
        totals = [sum(all(contains(bits,n) for n in starts(q)) for q in possible)
                  for bits in (balbits,genbits)]
        print(cutoff, len(possible), *totals)
    for q in (233,65537,999563,999983):
        print(q, 'balanced and arbitrary signs at its two starts',
              [[contains(bits,n) for n in starts(q)] for bits in (balbits,genbits)])
