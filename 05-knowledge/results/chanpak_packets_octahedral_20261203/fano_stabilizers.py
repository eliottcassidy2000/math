"""Count symmetries of seven Fano weights, with and without a target sum."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import permutations
from math import factorial, prod

from octa_fano import POINTS, STANDARD, layers, multisets, octahedral_terms, relabel


GROUP = tuple(p for p in permutations(POINTS) if relabel(STANDARD, p) == STANDARD)


def partitions(prefix=(0,)):
    if len(prefix) == 7:
        yield prefix
        return
    for color in range(max(prefix) + 2):
        yield from partitions(prefix + (color,))


def stabilizer(colors):
    return sum(all(colors[i] == colors[g[i]] for i in POINTS) for g in GROUP)


def palette_and_patterns():
    free = Counter()
    fixed = defaultdict(Counter)
    for pattern in partitions():
        lengths = tuple(sorted(Counter(pattern).values()))
        order = stabilizer(pattern)
        fixed[lengths][order] += 1
        if order == 1:
            free[len(lengths)] += 1
    assert sum(sum(row.values()) for row in fixed.values()) == 877
    return free, fixed


def main():
    assert len(GROUP) == 168
    free, patterns = palette_and_patterns()
    assert free == {4: 168, 5: 119, 6: 21, 7: 1}
    print('Free partitions by number of named weights:', sorted(free.items()))

    @lru_cache(None)
    def orbits(lengths):
        # Equal-sized blocks can be given these prescribed distinct weights in any order.
        namings = prod(factorial(v) for v in Counter(lengths).values())
        result = {}
        for order, count in patterns[lengths].items():
            orbits_of_size, remainder = divmod(count * namings * order, 168)
            assert remainder == 0
            result[order] = orbits_of_size
        return result

    bound = 11579
    terms = octahedral_terms(bound)
    reach = layers(terms, bound)
    by_cost = defaultdict(Counter)
    first = {}
    constant_targets = []
    for n in range(1, bound + 1):
        if reach[5] >> n & 1:
            continue
        cost = 6 if reach[6] >> n & 1 else 7
        for words in multisets(n, 7, 0, terms, reach):
            lengths = tuple(sorted(Counter(words).values()))
            counts = orbits(lengths)
            assert set(counts) == set(patterns[lengths])
            by_cost[cost, words.count(0)].update(counts)
            if 168 in counts:
                constant_targets.append(n)
            for order in counts:
                first.setdefault(order, (n, words))
    for key, counts in sorted(by_cost.items()):
        print('Min cost, zeros:', key, 'orbit counts by stabilizer:', sorted(counts.items()))
    print('First free orbit:', first[1])
    print('Maximum stabilizer:', max(first), first[max(first)])
    assert first[1][0] == 29 and constant_targets == [42, 308]
    assert sum(row[1] for row in by_cost.values()) == 16708
    assert sum(sum(row.values()) for row in by_cost.values()) == 19846


if __name__ == '__main__':
    main()
