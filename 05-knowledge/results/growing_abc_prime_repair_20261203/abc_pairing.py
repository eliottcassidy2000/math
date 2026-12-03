"""Actual Kummer prime quintets sharing golden ABC memory, without external libraries."""

from bisect import bisect_left, bisect_right
from collections import defaultdict
from itertools import chain
from math import isqrt


def check(condition, label):
    if not condition:
        raise ValueError(label)


def primes_through(n):
    sieve = bytearray(b'\1') * (n+1)
    sieve[:2] = b'\0\0'
    for d in range(2, isqrt(n)+1):
        if sieve[d]:
            sieve[d*d::d] = bytes((n-d*d)//d+1)
    return [p for p in range(11, n+1, 10) if sieve[p]]


def fib_test(p):
    a, b = 0, 1
    for bit in bin((p-1)//5)[2:]:
        c = a*(2*b-a) % p
        d = (a*a+b*b) % p
        a, b = (c, d) if bit == '0' else (d, (c+d) % p)
    return a == 0


def ideal_colors(p):
    """Return an actual fifth root of unity z for every available ideal exponent."""
    k = (p-1)//5
    h = 2
    while pow(h, k, p) == 1:
        h += 1
    generator = pow(h, k, p)
    marks = {}
    for i in range(1, 5):
        z = pow(generator, i, p)
        u = (2 + z + pow(z, -1, p)) % p
        value = pow(u, k, p)
        e = next(j for j in range(5) if pow(z, j, p) == value)
        marks[e] = min(z, marks.get(e, z))
    return marks


def floors(k):
    """floor(k alpha), alpha=(3-sqrt(5))/2, exactly at nonnegative k."""
    return (3*k-isqrt(5*k*k)-bool(k))//2


def state(n):
    a, c = floors(n+1), floors(n+2)
    return (a % 5, (n-a-c) % 5, c % 5)


def word_prefix(limit):
    word = "C"
    while len(word) < limit:
        word = word.replace("C", "ca").replace("A", "b").replace("B", "ca").upper()
    return word


def rank_match(primes, split):
    pos = list(chain.from_iterable((p,)*4 for p in primes if split[p]))
    neg = [p for p in primes if not split[p]]
    for x in primes[::73] + [primes[-1]]:
        a, b = bisect_right(pos, x), bisect_right(neg, x)
        # Extend the shorter finite stream by virtual primetokens greater than X.
        count = sum((i < a) != (i < b) for i in range(max(a, b)))
        check(count == abs(5*(a//4)-bisect_right(primes, x)), "boundary crossing")
    return len(pos)-len(neg)


def packets(primes, split, word, start, end, memory, boxes):
    buckets = defaultdict(lambda: ([], []))
    for p in primes[bisect_left(primes, start):bisect_left(primes, end)]:
        key = (boxes*(p-start)//(end-start), state(p-1), word[p-1:p-1+memory])
        plus, minus = buckets[key]
        (plus if split[p] else minus).append(p)
    packed = []
    remaining = 0
    for plus, minus in buckets.values():
        count = min(len(plus), len(minus)//4)
        packed.extend((plus[i], *minus[4*i:4*i+4]) for i in range(count))
        remaining += len(plus) + len(minus) - 5*count
    all_used = [p for packet in packed for p in packet]
    check(len(all_used) == len(set(all_used)), "disjoint primes")
    check(len(all_used) + remaining == bisect_left(primes, end)-bisect_left(primes, start),
          "coverage")
    mixed = sum(bool(a) and bool(b) for a, b in buckets.values())
    return sorted(packed), remaining, len(buckets), mixed


def fifo_demo(primes, split, word):
    """Replay dyadic refinement with visibly growing memory on the finite input."""
    records = {}
    waiting = []
    served = set()
    delayed = 0
    band = 8
    while band <= primes[-1]:
        m = max(1, isqrt(isqrt(band)))
        def record(p):
            return state(p-1), word[p-1:p-1+m]
        queues = defaultdict(lambda: ([], []))
        for p in sorted(waiting):
            queues[record(p)][int(not split[p])].append(p)
        for j in range(4):
            lo, hi = band+band*j//4, band+band*(j+1)//4
            for p in primes[bisect_left(primes, lo):bisect_left(primes, hi)]:
                key = record(p)
                records[p] = (band, j)
                queues[key][int(not split[p])].append(p)
            for key, (a, b) in list(queues.items()):
                k = min(len(a), len(b)//4)
                for i in range(k):
                    packet = (a[i], *b[4*i:4*i+4])
                    check(all(record(p) == key and p not in served for p in packet),
                          "FIFO cell or duplicate")
                    served.update(packet)
                    delayed += any(records[p] != (band, j) for p in packet)
                queues[key] = a[k:], b[4*k:]
        waiting = [p for a, b in queues.values() for p in (*a, *b)]
        band *= 2
    check(set(primes) == set(waiting) | served and not (set(waiting) & served),
          "queue conservation")
    check(sum(4 if split[p] else -1 for p in waiting) == 28, "net queue excess")
    print("FIFO demo, quintets, multibin quintets, still queued:", len(served)//5, delayed, len(waiting))


def main():
    n = 1_000_000
    primes = primes_through(n)
    word = word_prefix(n+65)
    split = {p: fib_test(p) for p in primes}
    for p in primes:
        mark = ideal_colors(p)
        check(mark.keys() == ({0} if split[p] else {1, 2, 3, 4}), "Frobenius exponent")
    print("eligible, split, signed unit excess:", len(primes), sum(split.values()), rank_match(primes, split))
    check((len(primes), sum(split.values())) == (19617, 3929), "eligible universe")
    fifo_demo(primes, split, word)
    for memory in (5, 21, 55):
        for boxes in (1, 8):
            result, remaining, cells, mixed = packets(primes, split, word, 500_000, n, memory, boxes)
            if memory == 21 and boxes == 8:
                close = min(result, key=lambda t: max(t)-min(t))
                check(close == (966431, 967321, 968041, 968761, 969481), "21-letter packet")
                check(tuple(ideal_colors(p)[i] for i, p in enumerate(close))
                      == (398140, 594920, 605809, 194544, 640762), "21-letter ideal marks")
            print("memory, norm boxes, occupied, mixed, quintets, unused:",
                  memory, boxes, cells, mixed, len(result), remaining)
    result, *_ = packets(primes, split, word, 11, 20_000, 7, 1)
    example = result[0]
    z = tuple(ideal_colors(p)[i] for i, p in enumerate(example))
    check(example == (211, 2711, 6311, 6481, 8641), "seven-letter packet")
    check(z == (55, 410, 5773, 4746, 26), "seven-letter ideal marks")
    print("sample primes:", example, "residue roots for exponents 0..4:", z)
    for p in example:
        print(p, state(p-1), word[p-1:p+6])


if __name__ == '__main__':
    main()
