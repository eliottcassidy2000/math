"""Exhaust the nine-Maker-move Snaky deadline on the infinite square lattice."""

from functools import cache
from itertools import combinations

from check_snaky_eight import (
    SNAKY, add, canonical, contains_core, length_counts, minimal_family,
    normalize, residual_board, shadow_map, touching, win_three,
)


def forks():
    """Simultaneous one-cell completions using at most eight Maker stones."""
    first = frozenset(SNAKY)
    result = set()
    for other in touching(first):
        if not 2 <= len(first & other) <= 4:
            continue
        for a in first - other:
            for b in other - first:
                result.add(canonical((first - {a}) | (other - {b})))
    assert length_counts(result) == {6: 19, 7: 52, 8: 419}
    return result


def six_candidates():
    # A pre-fork can be at most two moves from these six-stone parents.
    seeds = {canonical(q) for f in forks() for q in combinations(f, len(f) - 2)}
    assert length_counts(seeds) == {4: 81, 5: 333, 6: 2294}
    result = {canonical(SNAKY)}
    for k in seeds:
        k = frozenset(k)
        spare = 6 - len(k)
        live = [e for e in touching(k) if len(e & k) >= 3 - spare]
        neighbors = frozenset().union(*live) - k
        for j in range(spare + 1):
            result.update(canonical(k.union(q)) for q in combinations(neighbors, j))
    return result


def next_candidates(family, charged):
    seeds = {canonical(set(f) - {x}) for f in family for x in f}
    result = set()
    for seed in seeds:
        seed = frozenset(seed)
        spare = charged - len(seed)
        need = charged - 3  # Each live Snaky needs at least this many old stones.
        assert 0 <= spare <= need
        rows = [e for e in touching(seed) if len(e & seed) >= max(1, need - spare)]
        near = frozenset().union(*rows)
        for j in range(spare + 1):
            result.update(canonical(seed.union(q)) for q in combinations(near - seed, j))
        if spare > 0 and spare == need:
            # Any effective detached group uses every spare in a single copy.
            # The remote-cluster lemma reduces interacting groups to copies meeting near.
            for bridge in touching(near):
                result.update(canonical(seed.union(q)) for q in combinations(bridge - seed, spare))
    return result


def main():
    families, shadows = {}, {}
    candidates = six_candidates()
    families[6] = minimal_family(candidates, lambda p: win_three(residual_board(p, 3)[1]))
    assert length_counts(candidates) == {4: 81, 5: 3940, 6: 124053}
    assert length_counts(families[6]) == {4: 2, 5: 28, 6: 297}
    residual_board.cache_clear()
    shadows[6] = shadow_map(families[6])
    print("k=6", length_counts(candidates), length_counts(families[6]), flush=True)

    @cache
    def children(p, charged):
        family, covers = families[charged+1], shadows[charged+1]
        if contains_core(p, family):
            assert charged >= 4  # Here the live target list is finite.
            choices = set(residual_board(p, 9-charged)[0])
        else:
            choices = set()
            for n in {len(k) for k in covers}:
                for part in combinations(p, n):
                    offsets = covers.get(normalize(part), ())
                    choices.update(add(min(part), offset) for offset in offsets)
            choices -= set(p)
            if charged >= 4:
                choices &= set(residual_board(p, 9-charged)[0])
        return tuple((x, tuple(sorted((*p, x)))) for x in sorted(choices))

    @cache
    def future(p, charged):
        if charged >= 4:
            return frozenset(residual_board(p, 9-charged)[0])
        return frozenset().union(*(future(q, charged+1) | {x} for x, q in children(p, charged)))

    @cache
    def winning(p, charged, blocked=()):
        if charged >= 4:
            idx, edges = residual_board(p, 9-charged)
            blocked_mask = sum(idx.get(y, 0) for y in blocked)
            live = {e for e in edges if not e & blocked_mask}
            if not live or 0 in live:
                return 0 in live
            if charged == 6:
                return win_three(live)
        failures = None
        for x, q in children(p, charged):
            if x in blocked:
                continue
            support = future(q, charged+1)
            old = tuple(y for y in blocked if y in support)
            if not winning(q, charged+1, old):
                continue
            replies = (support | {x}) - set(blocked)
            if failures is not None:
                replies &= failures
            bad = {b for b in replies if b == x or not winning(q, charged+1, tuple(sorted((*old, b))))}
            failures = bad if failures is None else failures & bad
            if not failures:
                return True
        return False

    for charged in range(5, 0, -1):
        if not families[charged+1]:
            break
        if charged >= 4:
            candidates = next_candidates(families[charged+1], charged)
        else:
            assert {len(f) for f in families[charged+1]} == {charged+1}
            candidates = {canonical(set(f) - {x}) for f in families[charged+1] for x in f}
        if charged == 2:
            assert len(candidates) == 2
            replies = {((0, 0), (0, 1)): (0, -1), ((0, 0), (0, 2)): (0, 1)}
            assert candidates == replies.keys()
            for p, b in replies.items():
                for x, q in children(p, charged):
                    assert x == b or not winning(q, 3, (b,))
            families[charged] = set()
        else:
            families[charged] = minimal_family(candidates, lambda p: winning(p, charged))
        shadows[charged] = shadow_map(families[charged])
        print(f"k={charged}", length_counts(candidates), length_counts(families[charged]), flush=True)
    assert length_counts(families[5]) == {4: 7, 5: 152}
    assert length_counts(families[4]) == {4: 28}
    assert families[3] == {((0, 0), (0, 1), (0, 2))}
    assert families[2] == set()
    print("Both first defenses checked; Breaker survives through Maker's ninth move.")
    return families


if __name__ == "__main__":
    main()
