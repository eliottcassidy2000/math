"""Exact two-loss frontier for stable degree-eight swapped-bank palettes."""
from collections import Counter
from itertools import combinations
from palette_8_knight import (
    CORE, LONG, SHORT, labels, orbit, robust_43, rotate, score, scores,
)


def mul(x, y):
    """Multiplication in the commuting rotation algebra F2[R]/(R^8+1)."""
    z = 0
    while y:
        if y & 1:
            z ^= x
        x, y = rotate(x), y >> 1
    return z


def act(x, t):
    return tuple(sorted(min(orbit(mul(x, a))) for a in t))


def cosets():
    units = [x for x in LONG if x.bit_count() % 2]
    assert len(units) == 16
    groups = set()
    for x in units:
        assert sorted(act(x, LONG)) == list(LONG)
        sq = min(orbit(mul(x, x)))
        assert sq in (1, 21)
        if sq == 21:
            groups.add(tuple(sorted((1, x, sq, min(orbit(mul(sq, x)))))))
    assert len(groups) == 4
    cyclic = {act(x, g) for x in units for g in groups}
    optima = set(robust_43())
    assert cyclic <= optima and len(cyclic) == 16
    assert all(sum(x in t for t in optima) == 42 for x in units)
    assert all(sum(x in t for t in cyclic) == 4 for x in units)
    classes = {frozenset(act(x, t) for x in units) for t in optima}
    assert Counter(map(len, classes)) == {4: 4, 8: 5, 16: 7}
    assert set.union(*(set(c) for c in classes)) == optima
    print("cyclic generators as orbit sets", sorted(groups))
    print("classes by size", dict(Counter(map(len, classes))))
    return optima


def layers(a, k, floor):
    """Keep all k-long sets meeting the target and full one-loss safety."""
    # Delete two long orbits, one of each, or two short orbits.
    left = {t: score(CORE + a + t) for t in combinations(LONG, k-2)}
    single = tuple(combinations(a, len(a)-1))
    double = tuple(combinations(a, len(a)-2))
    middle = {}
    for t in combinations(LONG, k-1):
        if any(left[u] < floor for u in combinations(t, k-2)):
            continue
        if score(CORE + a + t) == 256:
            v = min(score(CORE + s + t) for s in single)
            if v >= floor:
                middle[t] = v
    for t in combinations(LONG, k):
        if t[:-1] not in middle:
            continue
        mixed = min(middle.get(s, 0) for s in combinations(t, k-1))
        if mixed < floor or any(score(CORE + s + t) < 256 for s in single):
            continue
        long = min(left[s] for s in combinations(t, k-2))
        short = {s: score(CORE + s + t) for s in double}
        best_possible = all(v == (256 if 17 in s or 119 in s else 248)
                            for s, v in short.items())
        yield t, min(long, mixed, min(short.values())), (
            long == mixed == 256 and best_possible)


def frontier(optima):
    for size, target, count in [(43, 176, 64), (47, 176, 64), (51, 240, 192),
                                (55, 240, 320), (59, 244, 58144), (63, 248, 77760)]:
        a = SHORT if size % 8 == 7 else (17, 119)
        k = (size - 3 - 4*len(a))//8
        hist = Counter()
        witnesses = {}
        strict = []
        for t, v, full in layers(a, k, target):
            hist[v] += 1
            witnesses.setdefault(v, t)
            if full:
                strict.append(t)
        assert max(hist) == target and hist[target] == count
        print(size, "guarantee, number, first long set", target, count, witnesses[target])
        if size < 63:
            assert not strict
    assert len(strict) == 9568 and (1, 3, 5, 7, 21, 91) in strict
    seen = Counter()
    per_family = Counter()
    for t in strict:
        sub = [s for s in combinations(t, 4) if s in optima]
        per_family[len(sub)] += 1
        seen.update(sub)
    assert set(seen) == optima
    assert per_family == {0: 3264, 1: 3520, 2: 1664, 3: 512, 4: 608}
    assert Counter(seen.values()) == {50: 64, 62: 64, 80: 8, 92: 24, 100: 8}
    print("strict 63", len(strict), "by contained 43s", dict(per_family))
    print("43 by strict extension count", dict(Counter(seen.values())))


def obstruction():
    # Independently isolate the three-long obstruction to getting 248 with five.
    s = CORE + SHORT
    level = {t for t in combinations(LONG, 3) if score(s + t) >= 248}
    assert len(level) == 1120
    for k, count in ((4, 616), (5, 0)):
        level = {t for t in combinations(LONG, k)
                 if all(r in level for r in combinations(t, k-1))}
        assert len(level) == count


def nested_witness():
    six = (1, 3, 5, 7, 21, 91)
    for reps in (CORE + (17, 119, 1, 7, 21, 91), CORE + (17, 119) + six, CORE + SHORT + six):
        assert set(scores(reps)) == {256}
        failures = {}
        for u, v in combinations(reps[2:], 2):
            val = score(tuple(x for x in reps if x not in (u, v)))
            if val != 256:
                failures[u, v] = val
        if len(labels(reps)) == 63:
            assert failures == {(17, 119): 248}
        elif len(labels(reps)) == 59:
            assert failures == {(17, 119): 244}
        else:
            assert min(failures.values()) == 152


if __name__ == "__main__":
    nested_witness()
    obstruction()
    frontier(cosets())

