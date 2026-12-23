"""Exact first-positive-layer census and controls for disjoint triangle costs."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations


def check(ok):
    if not ok:
        raise ArithmeticError("failed exact control")


def board(m, r):
    """A -> exterior -> B. The nine cross bits record wins of A over B."""
    n = 6 + r
    a = [0] * n
    for i, j in combinations(range(n), 2):
        if j < 6:
            win = ((j-i) % 3 == 1 if i//3 == j//3
                   else bool(m & (1 << (3*i+j-3))))
        else:
            win = i < 3 or i >= 6
        if win:
            a[i] |= 1 << j
        else:
            a[j] |= 1 << i
    return tuple(a)


def inside(a, s):
    ids = [i for i in range(len(a)) if s >> i & 1]
    return tuple(sum(((a[i] >> j) & 1) << k for k, j in enumerate(ids)) for i in ids)


def triangles(a):
    for i, j, k in combinations(range(len(a)), 3):
        if (a[i] >> j & 1) == (a[j] >> k & 1) == (a[k] >> i & 1):
            yield (1 << i) | (1 << j) | (1 << k)


def unique(a):
    return sum(not x & y for x, y in combinations(triangles(a), 2)) == 1


def paths(a):
    @lru_cache(None)
    def end(s, i):
        if not s:
            return 1
        return sum(end(s ^ (1 << j), j)
                   for j in range(len(a)) if (a[i] & s) >> j & 1)

    def h(s):
        if not s:
            return 1
        return sum(end(s ^ (1 << j), j)
                   for j in range(len(a)) if s >> j & 1)
    return h


def polynomial(a):
    """Count odd cycles independently by all permutations, then form packings."""
    n = len(a)
    cycles = Counter()
    for k in range(3, n+1, 2):
        for ids in combinations(range(n), k):
            for order in permutations(ids[1:]):
                seq = (ids[0],) + order + (ids[0],)
                if all(a[x] >> y & 1 for x, y in zip(seq, seq[1:])):
                    cycles[sum(1 << j for j in ids)] += 1

    @lru_cache(None)
    def evaluate(s, t):
        if not s:
            return 1
        b = s & -s
        return evaluate(s ^ b, t) + sum(t*m*evaluate(s ^ w, t)
                                       for w, m in cycles.items() if w & b and w & s == w)
    return evaluate


def census():
    surviving = {}
    for r in range(3):
        full = (1 << (6+r))-1
        hist = Counter()
        surviving[r] = set()
        for m in range(512):
            a = board(m, r)
            if not unique(a):
                continue
            surviving[r].add(m)
            h = paths(a)(full)
            hist[m.bit_count(), h] += 1
            if r <= 1 or r == 2 and m.bit_count() == 8:
                evaluate = polynomial(a)
                check(evaluate(full, 2) == h)
                check(evaluate(full, 3) - (3*h-1)//2 == 3)
        if r == 0:
            check({h for _, h in hist} == {9, 17, 23, 27, 29, 31, 33, 37, 43, 45})
        else:
            expect = {(6, 27*2**r+3): 6, (7, 18*2**r+7): 18,
                      (8, 9*2**r+9): 9, (9, 9): 1}
            if r == 1:
                expect[0, 99] = 1
            check(hist == expect)
        print("block size", r, "survivors", len(surviving[r]), "cross count and H", sorted(hist.items()))
    check(surviving[1] - surviving[2] == {0})
    check(not (surviving[2] - surviving[1]))
    for m in surviving[2]:
        for r in (3, 4):
            a = board(m, r)
            check(unique(a))
            expect = {6: 27*2**r+3, 7: 18*2**r+7, 8: 9*2**r+9, 9: 9}
            check(paths(a)((1 << len(a))-1) == expect[m.bit_count()])


def rotation(m):
    return sum(((m >> (3*i+j)) & 1) << (3*j+2-i)
               for i in range(3) for j in range(3))


def cross_bits():
    def code(m):
        return tuple(sum(((m >> (3*i+j)) & 1) << min(i, j)
                         for i in range(3) for j in range(3) if i-j == d)
                     for d in range(-2, 3))

    check(len({code(m) for m in range(512)}) == 512)
    for m in range(512):
        doubled = sum(((m >> (3*i+j)) & 1) << (3*i+j+4)
                      for i in range(2) for j in range(2))
        check(code(doubled) == tuple((2*x) % (1 << k)
                                    for x, k in zip(code(m), [1, 2, 3, 2, 1])))
        check(rotation(rotation(rotation(rotation(m)))) == m)
    for r in range(3):
        good = {m for m in range(512) if unique(board(m, r))}
        overlap = {m for m in good if rotation(m) in good}
        check(len(overlap) == [104, 35, 34][r])
        if r:
            check(overlap == good)
        else:
            fixed = {m for m in range(512) if rotation(rotation(m)) == m}
            check(len(fixed) == 32 and len(fixed & good) == 20)
            check(rotation(10) == 34 and (10 in good) != (34 in good))
        print("cross bits, block size, survivors, also surviving rotation", r,
              len(good), len(overlap))


def all_subset_check():
    # Each R has two specified disjoint triangles. Check the saving across all
    # their cross matrices, including boards with many other disjoint pairs.
    worst = Fraction()
    for m in range(512):
        a = board(m, 0)
        h = paths(a)
        evaluate = polynomial(a)
        check(all(h(s) == evaluate(s, 2) for s in range(64)))
        ratio = Fraction(sum(map(h, range(64))), 16*evaluate(63, 3))
        check(ratio <= 1)
        worst = max(worst, ratio)
    print("largest ratio in two-triangle path bound", worst)


def cutoffs():
    check(5**13 > 2**30 and 4**13 > 2**5*3**13)
    check(7**16 > 2**42)
    for q in (7, 8):
        check(1 + Fraction(q, q-2)-Fraction(32, 7*q*(q-2)) < Fraction(16, 7))
    check(Fraction(9, 9-2) == Fraction(9, 7))
    check(Fraction(109, 85)*Fraction(765, 763) == Fraction(9, 7))
    print("all rational cutoff comparisons verified")


if __name__ == "__main__":
    census()
    cross_bits()
    all_subset_check()
    cutoffs()
