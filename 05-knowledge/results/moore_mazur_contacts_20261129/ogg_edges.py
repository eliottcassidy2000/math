"""Enumerate quadratic-splitting assignments of the ten positive-genus Ogg levels."""
from collections import Counter
from itertools import combinations, permutations

POINTS = (2, 3, 5, 7, 13)
PRIMES = (11, 17, 19, 23, 29, 31, 41, 47, 59, 71)
EDGES = tuple(combinations(POINTS, 2))


def options(p):
    square = {q: pow(q, (p - 1) // 2, p) == 1 for q in POINTS}
    count = sum(square.values())
    assert count in (2, 3)
    minority = count == 2
    return [(edge, square[edge[0]] == minority, square[edge[0]])
            for edge in EDGES if square[edge[0]] == square[edge[1]]]


def enumerate_maps():
    choices = [options(p) for p in PRIMES]

    def extend(pairs, used, small, split):
        if len(pairs) == len(PRIMES):
            yield tuple(pairs), small, split
            return
        for edge, in_small, both_square in choices[len(pairs)]:
            if edge not in used:
                yield from extend(pairs + [edge], used | {edge}, small + in_small, split + both_square)

    return list(extend([], set(), 0, 0))


if __name__ == '__main__':
    assignments = enumerate_maps()
    minority_distribution = Counter(m for _, m, _ in assignments)
    best = max((m, s) for _, m, s in assignments)
    winners = [pairs for pairs, m, s in assignments if (m, s) == best]
    assert len(assignments) == 528
    assert minority_distribution[7] == 4 and best == (7, 7) and len(winners) == 1
    print('Minority-pair tally:', sorted(minority_distribution.items()))
    print('Optimum (minority pairs, positive pairs):', best)
    print('Unique assignment:', list(zip(PRIMES, winners[0])))
    absent_baby = {29, 41, 59, 71}
    maximum = max(sum(2 in edge for p, edge in zip(PRIMES, pairs) if p in absent_baby)
                  for pairs, _, _ in assignments)
    assert maximum == 3
    print('Maximum Baby-exception edges incident to 2:', maximum)

    # Prescribing the Baby-exception star separates the permutation into 4! and 6! parts.
    sizes = []
    for star_half in (True, False):
        primes = [p for p in PRIMES if (p in absent_baby) == star_half]
        edges = [edge for edge in EDGES if (2 in edge) == star_half]
        allowed = [{e for e, _, _ in options(p)} for p in primes]
        tally = Counter(sum(e not in choices for e, choices in zip(order, allowed))
                        for order in permutations(edges))
        assert min(tally) == 1
        sizes.append(tally[1])
    assert sizes == [3, 24]
    print('Minimum nonsplit pairs if both stars prescribed: 2; number of minimizers:', sizes[0] * sizes[1])
