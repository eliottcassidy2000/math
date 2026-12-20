"""Exhaustive checks for the two-direct-opening first merger."""
from itertools import accumulate, product
from collections import Counter


def check(x):
    if not x:
        raise AssertionError("direct merger check")


def rows(g):
    a = [g]
    while len(g) > 1:
        g = tuple(abs(x - y) for x, y in zip(g, g[1:]))
        a.append(g)
    return a


def wheel(g):
    a = tuple(accumulate(g, initial=0))
    return all(len({x % p for x in a}) < p for p in (3, 5, 7, 11))


def bins(g):
    a = tuple(accumulate(g, initial=0))
    starts = [z for z in (0, 1) if all((x + z) % 3 != 2 for x in a)]
    check(len(starts) == 1)
    bits = tuple((x + starts[0]) % 3 for x in a)
    d = tuple((x + b - c) // 3 for x, b, c in zip(g, bits, bits[1:]))
    return d, bits


def joint(d, a, b):
    k = tuple(accumulate(d, initial=0))
    for p in (5, 7, 11, 13, 17, 19, 23):
        if len({(3 * x + z) % p for zseq in (a, b) for x, z in zip(k, zseq)}) == p:
            return False
    return True


def ends(g, target):
    choices = {target}
    for row in rows(g)[::-1]:
        c = row[-1]
        choices = {y for x in choices for y in (c - x, c + x) if y >= 0}
    return [x for x in choices if x > 0]


def extend(g, target, both=False):
    for x in ends(g[1:], target):
        if wheel(g + (x,)):
            yield g + (x,)
    if both:
        for x in ends(g[:-1][::-1], target):
            if wheel((x,) + g):
                yield (x,) + g


def check_pair(g, h, a, b, u):
    delta = tuple(x ^ y for x, y in zip(a, b))
    e = int(u % 2 == 0)
    c = delta[2]
    check(tuple(x ^ c for x in delta) == (e, 1) + (0,) * (u - 1) + (1, e))
    check(g[2:u] == h[2:u])
    stitch = g[:u] + h[u:]
    r = rows(stitch)
    check(r[u - 1] == (4, 0, 4))
    check(r[u - 2] in ((0, 4, 4, 0), (4, 0, 0, 4)))
    for t, seq in ((g, (4, 1, 1)), (h, (1, 1, 4))):
        rr = rows(t)
        check(rr[u - 1] == seq)
        i = 0
        path = [3]
        for row in rr[-2::-1]:
            i += int(row[i] < row[i + 1])
            path.append(row[i])
        check(path[::-1] == [6] + [4] * (u - 1) + [3, 3])
    return c, r[u - 2][0]


def enumerate_pairs(u):
    cores = {(6, 2), (2, 6)}
    for _ in range(2, u):
        cores = {w for v in cores for w in extend(v, 0, True)}
    for g in cores:
        check(rows(g)[-1] == (4,))
        for e in (-2, -1, 1, 2):
            if g[0] + e > 0:
                changed = (g[0] + e,) + g[1:]
                check(rows(changed)[-1][0] % 3 != 1)
    right = {w for g in cores for v in extend(g, 1) for w in extend(v, 0)}
    reverse = {}
    for v in right:
        h = v[::-1]
        d, b = bins(h)
        reverse.setdefault(d, []).append((h, b))
    kinds = Counter()
    for g in right:
        d, a = bins(g)
        for h, b in reverse.get(d, []):
            if a == b:
                continue
            c, start = check_pair(g, h, a, b, u)
            kinds[c, start, joint(d, a, b)] += 1
    print("u, cores, right, pairs, joint, split", u, len(cores), len(right),
          sum(kinds.values()), sum(v for (_, _, j), v in kinds.items() if j), dict(kinds))


def responses():
    count = Counter()
    for a, b, l, r in product(range(25), range(25), (-1, 1), (-1, 1)):
        if min(a + l, b + r) < 0 or abs(a - b) % 3 != 1:
            continue
        ok = abs(a + l - b - r) % 3 == 1
        swap = a + l == b and b + r == a
        check(ok == (l == r or swap))
        if ok:
            check(abs(a + l - b - r) == abs(a - b))
        count["rejected" if not ok else "swapped" if swap else "parallel"] += 1
    print("edge responses", dict(count))


if __name__ == "__main__":
    responses()
    for size in range(5, 10):
        enumerate_pairs(size)
