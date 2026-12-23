"""Replay the 23-vertex ternary choice and induced Pell joins with integer arithmetic."""

from collections import Counter
from math import isqrt

HUB = 553
START = 144 * 18
BODY = tuple(144 * i for i in range(1, 24))
FULL = BODY + (HUB,)
TAIL = BODY[:15]


def square(n):
    return isqrt(n) ** 2 == n


def ends(labels, start):
    adj = {a: {b for b in labels if b != a and square(a + b)} for a in labels}
    count = Counter()

    def visit(v, seen):
        if len(seen) == len(labels):
            count[v] += 1
        for w in adj[v] - seen:
            visit(w, seen | {w})

    visit(start, {start})
    return count


def least_scale():
    for s in range(1, 13):
        for d in range(1, isqrt(7 * s * s) + 1):
            u, rem = divmod(7 * s * s, d)
            if rem or (u - d) % 2:
                continue
            x = ((u - d) // 2) ** 2 - 2 * s * s
            if x > 0 and square(x + 22 * s * s):
                yield s, x


def contacts(old, new):
    return {(x, y) for x in old for y in new if square(x + y)}


def join(old, scale, tail):
    body, target = (TAIL, 144 * 8) if tail else (FULL, START)
    a, b = 205, 4
    for n in range(100):
        assert a * a - START * b * b == HUB
        if n > 0 and (not tail or n % 2 == 0):
            ratio = 3 * b // 2 if tail else b
            h = scale * ratio
            new = tuple(x * h * h for x in body)
            if min(new) > max(old) and contacts(old, new) == {(HUB * scale**2, target * h**2)}:
                return old + new, h, n
        a, b = 19601 * a + START * 385 * b, 385 * a + 19601 * b
    raise AssertionError("finite replay cap exceeded")


if __name__ == "__main__":
    assert list(least_scale()) == [(12, HUB)]
    assert [isqrt(HUB + x) for x in BODY if square(HUB + x)] == [29, 43, 61]
    assert ends(BODY, START) == Counter({144 * j: 1 for j in (2, 9, 22)})
    counts = ends(FULL, START)
    assert counts[HUB] == 3 and sum(counts.values()) == 12
    assert ends(TAIL, 144 * 8) == Counter({144 * 9: 1})
    assert sum(x == y for x in FULL for y in (16 * z for z in FULL)) == 1
    assert sum(len(contacts((x,), [16 * y for y in FULL])) for x in FULL) == 25
    old, scale = FULL, 1
    for k in range(1, 9):
        capped, tail_scale, m = join(old, scale, True)
        if k <= 2:
            assert ends(capped, START) == Counter({144 * 9 * tail_scale**2: 3**k})
        old, scale, n = join(old, scale, False)
        print(f"{k} complete blocks, next Pell index {n}, alternative tail index {m}")
