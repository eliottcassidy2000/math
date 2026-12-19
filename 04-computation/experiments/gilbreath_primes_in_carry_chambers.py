"""Exact finite controls for shared prime marks and triangular differences."""
from collections import Counter
from itertools import combinations
from math import isqrt


def check(ok):
    if not ok:
        raise ArithmeticError("failed shared-chamber control")


def floor_alpha(n):
    # floor(n (sqrt(5)-1)/2), n positive
    return (isqrt(5*n*n)-n)//2


def phase(p, depth):
    return tuple(floor_alpha(1+(p << i)) - (floor_alpha(p+1) << i)
                 for i in range(1, depth+1))


def direction(run):
    row = list(run)
    directions = set()
    while len(row) > 1:
        d = [y-x for x, y in zip(row, row[1:])]
        if row != list(run):
            directions.update((t > 0)-(t < 0) for t in d)
        row = list(map(abs, d))
        check(all(x % 4 == 0 for x in row))
    if directions == {1}:
        return 1
    if directions == {-1}:
        return -1
    return 0


def geometry():
    # All subsequences in a small, separate test of the geometric construction.
    x = [64**j for j in range(8)]
    y = [x[-1]+1-v for v in reversed(x)]
    for seq, sign in ((x, 1), (y, -1)):
        for t in combinations(seq, 5):
            check(direction([4*j+1 for j in t]) == sign)
    check(direction([1, 5, 9]) == 0)
    print("geometric controls", 112, "tie control passed")


def main():
    geometry()
    X = 10**6
    flags = bytearray(b"\1")*(2*X)
    flags[:2] = b"\0\0"
    for j in range(2, isqrt(2*X)+1):
        if flags[j]:
            flags[j*j::j] = bytes((2*X-1-j*j)//j+1)
    primes = [p for p in range(X, 2*X) if flags[p]]
    check(len(primes) == 70435)
    marks = [phase(p, 6) for p in primes]
    for i, p in enumerate(primes[:-1]):
        if primes[i+1]-p <= 13:
            check(marks[i] != marks[i+1])
    trials = ((3, 1, 13, 44), (3, 2, 40, 74), (4, 1, 80, 21), (4, 2, 80, 0))
    for r, k, span, count in trials:
        table, examples = Counter(), {}
        for i in range(len(primes)-r+1):
            run = primes[i:i+r]
            if run[-1]-run[0] > span or len({p % 4 for p in run}) > 1:
                continue
            label = marks[i][:k]
            if any(marks[i+j][:k] != label for j in range(1, r)):
                continue
            sign = direction(run)
            if not sign:
                continue
            b = run[0] % 4
            table[label, b, sign] += 1
            examples.setdefault((label, b, sign), run)
        print("r, K, span", r, k, span, "marked counts", sorted(table.items()))
        check(sum(table.values()) == count)
        if not count:
            continue
        key = next((t, b) for t, b, s in sorted(table) if (t, b, -s) in table)
        print("opposite examples", key, examples[key+(-1,)], examples[key+(1,)])


if __name__ == "__main__":
    main()
