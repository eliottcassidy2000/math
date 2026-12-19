"""Exact checks for gilbreath-prime-entrance-tests.md."""

from collections import Counter, defaultdict
from itertools import accumulate, product


def check(v):
    if not v:
        raise AssertionError("entrance check failed")


def folds(a):
    return tuple(abs(x - y) for x, y in zip(a, a[1:]))


def all_rows(a):
    rows = [a]
    while len(rows[-1]) > 1:
        rows.append(folds(rows[-1]))
    return rows


def offsets(g):
    return tuple(accumulate(g, initial=0))


def wheel(g):
    a = offsets(g)
    # At most 11 vertices for the enumerated cones.
    return all(len({x % p for x in a}) < p for p in (3, 5, 7, 11))


def bins(g):
    a = offsets(g)
    starts = [z for z in (0, 1) if all((x + z) % 3 != 2 for x in a)]
    check(len(starts) == 1)
    bits = tuple((x + starts[0]) % 3 for x in a)
    d = tuple((x + b - c) // 3 for x, b, c in zip(g, bits, bits[1:]))
    check(all(3 * x + c - b == gap for gap, x, b, c in zip(g, d, bits, bits[1:])))
    return d, bits


def joint(d, a, b):
    k = offsets(d)
    # Each signed vertex is 6k - 1 + 2z plus a common multiple of 6.
    for p in (5, 7, 11, 13, 17, 19):
        if len({(3 * x + z) % p for word in (a, b) for x, z in zip(k, word)}) == p:
            return False
    return True


def new_ends(g, target):
    # g lists all older gaps of one skipped cone, left to right.
    centers = [row[-1] for row in all_rows(g)]
    choices = {target}
    for c in centers[::-1]:
        choices = {v for x in choices for v in (c + x, c - x) if v >= 0}
    return [x for x in choices if x > 0]


def extend(g, target):
    for x in new_ends(g[1:], target):
        w = g + (x,)
        if wheel(w):
            yield w
    for x in new_ends(g[:-1][::-1], target):
        w = (x,) + g
        if wheel(w):
            yield w


def direct_path(g):
    i = 0
    path = [3]
    rows = all_rows(g)
    check(rows[-1] == (3,))
    for row in rows[-2::-1]:
        i += int(row[i] < row[i + 1])
        path.append(row[i])
    return path[::-1], rows[-2].index(4) if 4 in rows[-2] else None


def enumerate_entrances(u):
    by_steps = defaultdict(dict)
    for G, a, r in ((6, 2, 1), (7, 3, 1), (7, 2, 2), (6, 1, 2), (6, 1, 3)):
        words = {(G, a), (a, G)}
        for t in range(2, u + 1):
            cost = int(t == r or t == u)
            words = {w for v in words for w in extend(v, cost)}
        for g in words:
            path, j = direct_path(g)
            check(path == [G] + [5] * (r - 1) + [4] * (u - r) + [3])
            d, bits = bins(g)
            by_steps[d][bits] = (G, r, j)
    counts = Counter()
    for d, group in by_steps.items():
        for a, (G, r, j) in group.items():
            if (G, r) != (6, 1):
                continue
            counts["direct"] += 1
            for b, (H, h, l) in group.items():
                if a == b:
                    continue
                counts["cross"] += 1
                counts["joint"] += int(joint(d, a, b))
                counts["same"] += int(j == l)
                delta = [x ^ y for x, y in zip(a, b)]
                overlap = delta[max(j, l):min(j, l) + u + 1]
                check(any(overlap) and overlap[:-4] == overlap[4:])
                if j == l:
                    check((H, h) == (7, 2))
                    check(all(x != y for x, y in zip(overlap, overlap[2:])))
    print("u, total, direct, different lifts, joint, same four",
          u, sum(len(w) for w in by_steps.values()),
          *(counts[x] for x in ("direct", "cross", "joint", "same")))


def route_checks():
    count = failures = 0
    # For a binary cut with fixed odd apex, its winning path is its
    # full list of odd-parent directions. Compare it with exact inversion.
    for depth in range(12):
        for word in product((0, 1), repeat=depth + 1):
            rows = all_rows(word)
            if rows[-1][0] != 1:
                continue
            j = 0
            moves = []
            for row in rows[-2::-1]:
                moves.append(row[j + 1])
                j += row[j + 1]
            start = [1]
            for side in moves[::-1]:
                old = start if side == 0 else start[::-1]
                trial = [all_rows(old + [x])[-1][0] for x in (0, 1)]
                check(sorted(trial) == [0, 1])
                old = old + [trial.index(1)]
                start = old if side == 0 else old[::-1]
            check(tuple(start) == word)
            count += 1
        if depth >= 2:
            failures += sum(1 for word in product((0, 1), repeat=depth + 1)
                            if all_rows(word)[-1][0])
    check(failures > 1)
    print("route inversions", count)


def changed_path_checks():
    pairs = shift_checks = 0
    for depth in range(1, 9):
        words = []
        for w in product((0, 1), repeat=depth + 1):
            rows = all_rows(w)
            if rows[-1][0] != 1:
                continue
            path = []
            j = 0
            for line in rows[-2::-1]:
                path.append(line[j + 1])
                j += line[j + 1]
            # Treat the bits of w as the two-valued top cut (units of
            # three). Integrate to get the corresponding vertex bits.
            vertices = tuple(t % 2 for t in accumulate(w, initial=0))
            words.append((vertices, path[::-1]))
        for i, (a, pa) in enumerate(words):
            for b, pb in words[:i]:
                k = max(j + 1 for j, (x, y) in enumerate(zip(pa, pb)) if x != y)
                delta = tuple(x ^ y for x, y in zip(a, b))
                check(all(all_rows(delta)[k]))
                check(len(a) - k <= (1 << bin(k).count("1")) * sum(delta))
                pairs += 1
                # Shift the entrance coordinate to any date t<k. The
                # starts of either pair of four parents differ by <=k-t+1.
                for t in range(k):
                    diff = abs(sum(pa[t:k]) - sum(pb[t:k]))
                    check(diff + 1 <= k - t + 1)
                    check(t + 1 - (diff + 1) >= 2 * t - k)
                    shift_checks += 1
    print("last disagreements, overlap tests", pairs, shift_checks)


def controls():
    g = (3, 6, 6, 6, 2, 6, 10)
    h = (4, 5, 6, 7, 2, 7, 9)
    d, a = bins(g)
    e, b = bins(h)
    check(d == e == (1, 2, 2, 2, 1, 2, 3) and joint(d, a, b))
    check(direct_path(g) == ([6, 4, 4, 4, 4, 4, 3], 1))
    check(direct_path(h) == ([7, 5, 4, 4, 4, 4, 3], 0))
    g = (6, 6, 6, 2, 6, 10, 2, 13, 3, 6, 2)
    h = (5, 6, 7, 2, 7, 8, 3, 13, 2, 6, 3)
    d, a = bins(g)
    e, b = bins(h)
    check(d == e and not joint(d, a, b))
    check(all_rows(g)[6] == all_rows(h)[6] == (4, 1, 1, 1, 1))
    check(direct_path(g)[0] == [6] + [4] * 6 + [3] * 4)
    check(direct_path(h)[0] == [7, 5] + [4] * 5 + [3] * 4)
    check(tuple(x ^ y for x, y in zip(a, b)) == (0, 1, 1, 0) * 3)
    print("two controls passed")


if __name__ == "__main__":
    controls()
    route_checks()
    changed_path_checks()
    for size in range(5, 10):
        enumerate_entrances(size)
