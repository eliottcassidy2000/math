"""Infinite-board move-eight certificate. Internal points are (row, column)."""

from collections import Counter, defaultdict
from functools import cache, reduce
from itertools import combinations
from operator import and_, or_


SNAKY = ((0, 0), (0, 1), (0, 2), (0, 3), (1, 3), (1, 4))
LEFT = (0, -1)


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def sub(a, b):
    return a[0] - b[0], a[1] - b[1]


def orientations(shape):
    for swap in (False, True):
        for sr in (-1, 1):
            for sc in (-1, 1):
                yield tuple((sr*c, sc*r) if swap else (sr*r, sc*c) for r, c in shape)


def normalize(shape):
    ordered = sorted(shape)
    return tuple(sub(s, ordered[0]) for s in ordered)


@cache
def canonical_sorted(shape):
    return min(normalize(q) for q in orientations(shape))


def canonical(shape):
    return canonical_sorted(tuple(sorted(shape)))


OFFSETS = {tuple(sorted(sub(v, origin) for v in shape))
           for shape in orientations(SNAKY) for origin in shape}


@cache
def touching_one(a):
    return frozenset(frozenset(add(a, offset) for offset in shape) for shape in OFFSETS)


def touching(points):
    return frozenset().union(*(touching_one(a) for a in points))


def candidates(k):
    # Every live copy contains k-2 old stones. Fix that many in the reference copy.
    result = set()
    for fixed in combinations(SNAKY, k - 2):
        fixed = frozenset(fixed)
        live = [e for e in touching(fixed) if len(fixed & e) >= k - 4]
        possible = frozenset().union(*live) - fixed
        for extra in range(3):
            for spare in combinations(possible, extra):
                result.add(canonical(fixed.union(spare)))
    return result


@cache
def residual_board(occupied, turns):
    cells = frozenset(occupied)
    residuals = {e - cells for e in touching(cells) if len(e - cells) <= turns}
    points = sorted(frozenset().union(*residuals))
    index = {p: 1 << j for j, p in enumerate(points)}
    masks = frozenset(sum(index[p] for p in e) for e in residuals)
    return index, masks


def bits(mask):
    while mask:
        b = mask & -mask
        mask -= b
        yield b


def tactics(residuals):
    if 0 in residuals:
        return {0}
    singles = {row for row in residuals if row.bit_count() == 1}
    pairs = [row for row in residuals if row.bit_count() == 2]
    return singles | {a | b for a, b in combinations(pairs, 2) if a & b}


def win_two(residuals):
    supports = tactics(residuals)
    return bool(supports) and not reduce(and_, supports)


def win_three(residuals):
    if 0 in residuals:
        return True
    failures = None
    for x in bits(reduce(or_, residuals, 0)):
        after = {e & ~x for e in residuals if (e & ~x).bit_count() <= 2}
        supports = tactics(after)
        if not supports or reduce(and_, supports):
            continue  # Even a first Breaker pass allows a later defense.
        bad = {x}
        for b in bits(reduce(or_, supports, 0)):
            if failures is not None and b not in failures:
                continue
            surviving = [s for s in supports if not s & b]
            if not surviving or reduce(and_, surviving):
                bad.add(b)
        failures = bad if failures is None else failures & bad
        if not failures:
            return True
    return False


def contains_core(position, family):
    return any(canonical(part) in family for n in {len(f) for f in family}
               for part in combinations(position, n))


def minimal_family(positions, test):
    winners = set()
    for p in sorted(positions, key=lambda a: (len(a), a)):
        if not contains_core(p, winners) and test(p):
            winners.add(p)
    return winners


def shadow_map(family):
    result = defaultdict(set)
    for shape in family:
        for image in orientations(shape):
            for x in image:
                rest = set(image) - {x}
                result[normalize(rest)].add(sub(x, min(rest)))
    return result


def eligible_moves(p, family, shadow, live_cells):
    if contains_core(p, family):
        return set(live_cells)
    options = set()
    for n in {len(f) for f in shadow}:
        for part in combinations(p, n):
            options.update(add(min(part), offset) for offset in shadow.get(normalize(part), ()))
    return (options - set(p)) & set(live_cells)


def four_candidates(five):
    pool = set()
    for f in five:
        for x in f:
            seed = set(f) - {x}
            pool.add(canonical(seed))
            if len(seed) == 3:
                nearby = set().union(*touching(seed)) - seed
                pool.update(canonical(seed | {z}) for z in nearby)
    return pool


def length_counts(family):
    return dict(sorted(Counter(map(len, family)).items()))


def main():
    families, shadows = {}, {}
    for k, test in ((6, win_two), (5, win_three)):
        choices = candidates(k)
        fam = minimal_family(choices, lambda p: test(residual_board(p, 8-k)[1]))
        families[k], shadows[k] = fam, shadow_map(fam)
        print(f"k={k}: candidates {length_counts(choices)}, minimal wins {length_counts(fam)}")
    assert length_counts(families[6]) == {5: 6, 6: 66}
    assert length_counts(families[5]) == {4: 2, 5: 28}

    @cache
    def successors(p, k):
        active, _ = residual_board(p, 8-k)
        eligible = eligible_moves(p, families[k+1], shadows[k+1], active)
        return tuple((x, tuple(sorted((*p, x)))) for x in sorted(eligible))

    @cache
    def winning(p, k, blocked=()):
        idx, edges = residual_board(p, 8-k)
        blocked_mask = sum(idx.get(y, 0) for y in blocked)
        live = {e for e in edges if not e & blocked_mask}
        if not live or 0 in live:
            return 0 in live
        if k == 5:
            return win_three(live)
        failures = None
        for x, q in successors(p, k):
            if x in blocked:
                continue
            child_cells, _ = residual_board(q, 7-k)
            old = tuple(y for y in blocked if y in child_cells)
            if not winning(q, k+1, old):
                continue
            replies = (set(child_cells) | {x}) - set(blocked)
            if failures is not None:
                replies &= failures
            bad = {y for y in replies if y == x or not winning(q, k+1, tuple(sorted((*old, y))))}
            failures = bad if failures is None else failures & bad
            if not failures:
                return True
        return False

    choices = four_candidates(families[5])
    families[4] = minimal_family(choices, lambda p: winning(p, 4))
    shadows[4] = shadow_map(families[4])
    assert length_counts(choices) == {3: 4, 4: 190}
    assert length_counts(families[4]) == {4: 7}
    print(f"k=4: candidates {length_counts(choices)}, minimal wins {length_counts(families[4])}")
    triples = {canonical(set(f) - {x}) for f in families[4] for x in f}
    assert len(triples) == 11
    for p in triples:
        assert LEFT not in p
        # Explicit first defense, stronger than failure of the unrestricted minimax.
        for x, q in successors(p, 3):
            assert x == LEFT or not winning(q, 4, (LEFT,))
        assert not winning(p, 3)
    print("k=3: all 11 triples lose after Breaker plays immediately left of their canonical origin")


if __name__ == "__main__":
    main()
