"""Finite controls for signed second-row separation of mod-three strips."""
from collections import Counter
from itertools import combinations, product


def check(ok, *data):
    if not ok:
        raise AssertionError(data)


def diff(word):
    return tuple(b-a for a, b in zip(word, word[1:]))


def absdiff(word):
    return tuple(map(abs, diff(word)))


def strip(gaps, u):
    for _ in range(u-1):
        gaps = absdiff(gaps)
    return all(y % 3 == 1 for y in gaps)


def bins_and_signs(gaps, initial):
    p = [5+2*initial]
    for a in gaps:
        p.append(p[-1]+2*a)
    k = tuple((a+1)//6 for a in p)
    z = tuple((a+1) % 6 // 2 for a in p)
    check(all(v in (0, 1) for v in z))
    return k, z


def longest(matches):
    run = best = 0
    for good in matches:
        run = run+1 if good else 0
        best = max(best, run)
    return best


def compare(first, second, counts):
    u, z, x = first
    v, w, y = second
    U = max(u, v)
    m = len(z)
    check(len(x) == len(y) == m-2)
    check((u, z) != (v, w))
    counts['pairs'] += 1
    if u != v:
        counts['unequal'] += 1
    if u == v:
        check(longest(a == b for a, b in zip(z, w)) < u)
    unit = sum(a != b for a, b in zip(x, y))
    check(2*m <= (unit+2)*max(U, 4),
          first, second, unit)
    # Any nonlisted positive ratio matches only simultaneous zeros.
    ratios = {(1, 1)} | {(abs(b), abs(a)) for a, b in zip(x, y) if a*b > 0}
    for num, den in ratios:
        counts['ratios'] += 1
        mask = [den*b == num*a for a, b in zip(x, y)]
        bound = 3 if u == v == 2 else U-1
        check(longest(mask) < bound, first, second, num, den)
        check(mask.count(False) >= (m-2)//bound)
        if u == v == 2 and num != den:
            check(not any(a and b for a, b in zip(mask, mask[2:])))
            check(mask.count(False) >= (m-3)//2)
        if num == den and u == v == 2:
            check(longest(mask) < 2)


def exhaustive():
    counts = Counter()
    for m in range(3, 8):
        for steps in product(range(4), repeat=m-1):
            counts['tapes'] += 1
            valid = []
            for z in product((0, 1), repeat=m):
                g = tuple(3*d+v for d, v in zip(steps, diff(z)))
                if min(g) <= 0:
                    continue
                counts['words'] += 1
                x = diff(g)
                row = g
                for u in range(2, m):
                    row = absdiff(row)
                    if all(a % 3 == 1 for a in row):
                        counts['strips'] += 1
                        valid.append((u, z, x))
                        break  # higher rows are all 0 mod 3
            for a, b in combinations(valid, 2):
                compare(a, b, counts)
    print('exhaustive', dict(counts))


def pinned_triples():
    """Both end triples agree. No primality is needed for this local test."""
    equal = unequal = 0
    for U in range(4, 9):
        m = U+7
        groups = {}
        for z in product((0, 1), repeat=m):
            row = tuple(3+d for d in diff(z))
            x = diff(row)
            for u in range(2, U+1):
                row = absdiff(row)
                if all(a % 3 == 1 for a in row):
                    groups.setdefault((z[:3], z[-3:]), []).append((u, x))
                    break
        for words in groups.values():
            for (u, x), (v, y) in combinations(words, 2):
                if max(u, v) != U:
                    continue
                equal += u == v
                unequal += u != v
                check(sum(abs(a-b) == 1 for a, b in zip(x, y)) >= 2)
                for c, d in product(range(3), repeat=2):
                    if c or d:
                        check(sum((c*a+d*b) % 3 != 0 for a, b in zip(x, y)) >= 2)
    print('end triples matched', equal, unequal)


def controls():
    counts = Counter()

    def example(g, h, u, a, b):
        k, z = bins_and_signs(g, a)
        l, w = bins_and_signs(h, b)
        check(k == l and z != w)
        check(strip(g, u) and strip(h, u))
        compare((u, z, diff(g)), (u, w, diff(h)), counts)

    g, h = (3, 7, 3), (4, 5, 4)
    example(g, h, 2, 0, 0)
    check(diff(g) == tuple(4*a for a in diff(h)))
    for u, g, h in ((2, (3, 4, 3, 2), (2, 3, 4, 3)),
                    (3, (9, 7, 6, 8), (8, 6, 7, 9))):
        example(g*8, h*8, u, 0, 1)
        check(sum(x != y for x, y in zip(diff(g+g[:1]), diff(h+h[:1]))) == 2)
    for u in range(2, 66):
        z = tuple((i//u) % 2 for i in range(4*u+1))
        g = tuple(3+x for x in diff(z))
        h = tuple(3-x for x in diff(z))
        dyadic = u & (u-1) == 0
        check(strip(g, u) == dyadic == strip(h, u))
        if dyadic:
            example(g, h, u, 0, 1)
            check(longest(x == y for x, y in zip(diff(g), diff(h))) == u-2)
            lo = diff(g+g[:1])
            hi = diff(h+h[:1])
            check(sum(x != y for x, y in zip(lo, hi)) == 8)
            check(all(x == -y for x, y in zip(lo, hi)))
    p = (9859, 9871, 9883, 9887, 9901, 9907, 9923)
    g = tuple(a//2 for a in diff(p))
    check(strip(g, 3) and g[:3] == (6, 6, 2))
    check(not any(strip(g, u) for u in (2, 4, 5, 6)))
    print('controls passed')


if __name__ == '__main__':
    controls()
    pinned_triples()
    exhaustive()
