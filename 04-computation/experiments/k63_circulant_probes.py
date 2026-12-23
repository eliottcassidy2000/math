"""Exact finite checks. All probes are inverse-pair slots, indexed from one."""
from collections import Counter
from itertools import combinations, product
from math import isqrt, prod


def prime(n):
    return n >= 2 and all(n % j for j in range(2, isqrt(n)+1))


def cycle_data(i, h):
    n = 2**i-1
    seen = set()
    for start in range(1, n//2+1):
        if start in seen:
            continue
        d = start
        mask = 0
        while True:
            slot = min(d, n-d)
            seen.add(slot)
            mask |= 1 << (slot-1)
            d = (d << h) % n
            if d in (start, n-start):
                yield mask, (d != start)
                break


def exhaustive_displacement(i):
    n = 2**i-1
    for h in range(i):
        predicted = Counter({0: 1})
        for cycle, twist in cycle_data(i, h):
            l = cycle.bit_count()
            weights = Counter(sum(bits) for bits in product((0, 1), repeat=l)
                              if sum(bits) % 2 == twist)
            new = Counter()
            for x, count in predicted.items():
                for y, ways in weights.items():
                    new[x+y] += 2*count*ways
            predicted = new
        actual = Counter()
        for b in product((0, 1), repeat=n//2):
            word = (0,) + b + tuple(1-x for x in reversed(b))
            actual[sum(word[d] != word[d*2**h % n] for d in range(1, n//2+1))] += 1
        assert predicted == actual


def probe_count(i):
    a = (i & -i).bit_length()-1
    tests = []
    for h in range(1, i):
        if h % 2**a:
            tests.append([c for c, neg in cycle_data(i, h) if neg])
    hits = 0
    for reads in combinations(range(2**(i-1)-1), a):
        mask = sum(1 << j for j in reads)
        if all(any(c & mask == c for c in test) for test in tests):
            hits += 1
    return hits


def recurrence(a):
    out = [1]
    for r in range(a):
        m = 2**(2**r-1)
        out.append(m*out[-1] + (m//2*out[-2] if r else 0))
    return out


if __name__ == "__main__":
    for i in range(2, 5):
        exhaustive_displacement(i)
    for i in (2, 4, 6, 8):
        assert probe_count(i) == recurrence((i & -i).bit_length()-1)[-1]
    neg6 = sorted(c.bit_count() for c, neg in cycle_data(6, 1) if neg)
    assert neg6 == [1, 3]
    fermat = [2**(2**r)+1 for r in range(5)]
    assert prod(fermat) == 2**32-1 and all(map(prime, fermat))
    assert prime(2**31-1) and (2**30-1) == 31*34636833
    counts = []
    for f in fermat:
        seen = set()
        cnt = 0
        for x in range(1, f):
            if x in seen:
                continue
            y = x
            while y not in seen:
                seen.add(y)
                y = 2*y % f
            assert y == x and f-x in seen
            cnt += 1
        counts.append(cnt)
    assert sum(counts) == 2068
    assert recurrence(5) == [1, 1, 3, 28, 3776, 124190720]
    print("negative cycles", counts, "| probe banks", recurrence(5))
