"""Exact disjoint Young covers of prime absolute differences. No image input."""
from itertools import product

from gilbreath_nested_staircases import odd_primes, triangle


def witnesses(gaps, h):
    return sorted(((x, x + t + 1) for t, row in enumerate(triangle(gaps))
                   for x, value in enumerate(row) if value >= h),
                  key=lambda w: (w[1], -w[0]))


def components(intervals):
    # Nondecreasing right ends. Each item is the new component after one insertion.
    stack = []
    for a, b in intervals:
        while stack and stack[-1][1] > a:
            a = min(stack.pop()[0], a)
        stack.append((a, b))
        yield a, b


def chain(intervals, a, b):
    # Farthest extension at each step, requiring one shared top cell.
    candidates = [(l, r) for l, r in intervals if a <= l < r <= b]
    path = []
    tip = a + 1
    while not path or tip < b:
        left, right = max(((l, r) for l, r in candidates if l < tip),
                          key=lambda w: (w[1], -w[0]))
        assert not path or right > tip
        path.append((left, right))
        tip = right
    return path


def arms(gaps, m, h):
    """Each side of the cut is nonempty. Return True if the cut is free."""
    corner = abs(gaps[m-1] - gaps[m])
    if corner >= h:
        return False
    for row in (gaps[m-1::-1], gaps[m:]):
        a = corner
        while len(row) > 1:
            row = [abs(x-y) for x, y in zip(row, row[1:])]
            a = abs(a - row[0])
            if a >= h:
                return False
    return True


def check_arms():
    n = 0
    for tape in product(range(5), repeat=6):
        intervals = witnesses(tape, 2)
        for h in (2, 3):
            if h == 3:
                intervals = witnesses(tape, h)
            for m in range(1, len(tape)):
                assert arms(tape, m, h) == (not any(a < m < b for a, b in intervals))
                n += 1
    print("arm checks", n)


def check_two_layers():
    a, last = 2, [0, 0]
    for i in range(120):
        b = 2*a - 1
        next_a = (3*b + 3)//4
        assert next_a > a >= last[i % 2] + 1
        assert (4*(next_a-1))//3 < b <= (4*next_a)//3
        assert a - (b-a-1) == 2
        last[i % 2] = b
        a = next_a
    print("two-layer check to", a-1)


def check_primes():
    q = odd_primes(4000)
    gaps = [(y-x)//2 for x, y in zip(q, q[1:])]
    for h, slope, margin, first in (
            (2, 3, 1, (21, 29)), (2, 3, 0, (21, 30)),
            (3, 3, 1, (22, 31)), (3, 3, 0, (22, 31)),
            (2, 1, 2, (85, 170)), (2, 1, 1, (85, 171))):
        intervals = witnesses(gaps, h)
        bad = next((a, b) for a, b in components(intervals)
                   if a < slope*(b-a-1) + margin)
        assert bad == first
        path = chain(intervals, *bad)
        print((h, slope, margin), bad, q[bad[1]], len(path), path)
        if (h, slope, margin) == (2, 1, 1):
            assert len(path) == 14
            assert all(a >= (b-a-1) + 2 for a, b in intervals)
            assert (85, 388) in components(intervals)
            print("deeper forced piece", (85, 388), "apex", (85, 302),
                  "chain length", len(chain(intervals, 85, 388)))
    for h in (2, 3):
        intervals = witnesses(gaps, h)
        print("free cuts in", len(gaps), "gaps, h =", h,
              sum(not any(a < m < b for a, b in intervals)
                  for m in range(1, len(gaps))))


if __name__ == "__main__":
    check_primes()
    check_arms()
    check_two_layers()
