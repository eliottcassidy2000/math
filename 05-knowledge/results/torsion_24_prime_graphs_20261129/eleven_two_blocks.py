"""All bounded-visit two-block completions of the marked square and pentagon."""

from collections import Counter
from itertools import combinations

from eleven_bridge import path_count


LABELS = (2, 3, 4, 5, 7, 11, 13)
FIXED = {(4, 5), (4, 7), (7, 3), (3, 5), (5, 2), (2, 13), (13, 11), (11, 4)}
FREE = [pair for pair in combinations(LABELS, 2) if pair not in FIXED and pair[::-1] not in FIXED]
RECEIVERS = list(combinations((2, 3, 7, 11, 13), 2))


def completions():
    for mask in range(1 << len(FREE)):
        yield FIXED | {pair[::-1] if mask & (1 << i) else pair for i, pair in enumerate(FREE)}


def bounded_visits(arcs, vertex, other):
    outgoing = {b for a, b in arcs if a == vertex}
    incoming = set(LABELS) - {vertex} - outgoing
    return any(len(side) == 1 and other not in side for side in (incoming, outgoing))


def clone_count(arcs, doubled):
    vertices = [(v, i) for v in LABELS for i in range(1 + (v in doubled))]
    directed = {(a, b) for a in vertices for b in vertices
                if (a[0], b[0]) in arcs or (a[0] == b[0] and a[1] < b[1])}
    return path_count(vertices, directed)


def coefficients(arcs, i, j):
    a = path_count(LABELS, arcs)
    hi, hj = clone_count(arcs, {i}), clone_count(arcs, {j})
    hboth = clone_count(arcs, {i, j})
    numerators = (hi - a, hj - a, hboth - hi - hj + a)
    divisors = (2, 2, 4)
    if any(n < 0 or n % d for n, d in zip(numerators, divisors)):
        raise ValueError(numerators)
    return (a, *(n // d for n, d in zip(numerators, divisors)))


def crosses(target, before, after):
    """Return all (m,n) solving the two exact equations, allowing either sign."""
    a, b, c, d = before
    aa, bb, cc, dd = after
    if min(b, c) < 1:
        raise ValueError("The exact exponent bound needs positive linear coefficients")
    for m in range(1, (target + 3).bit_length() + 1):
        x = 2**m - 2
        for sign in (-1, 1):
            y, remainder = divmod(target + sign - a - b * x, c + d * x)
            if remainder or y < 0 or (y + 2) & (y + 1):
                continue
            if aa + bb * x + (cc + dd * x) * y == target - sign:
                yield m, (y + 2).bit_length() - 1


def check_496():
    """Count collapsed words for the explicit two- and three-visit receivers."""
    arcs = FIXED | {pair[::-1] if 240 & (1 << i) else pair for i, pair in enumerate(FREE)}
    profiles = []
    for orientation in (arcs, (arcs - {(4, 5)}) | {(5, 4)}):
        counts = Counter()

        def extend(last, pending, r, s):
            if not pending and r and s:
                counts[r, s] += 1
            for vertex in pending | {3, 11}:
                if last is None or (last, vertex) in orientation:
                    extend(vertex, pending - {vertex}, r + (vertex == 3), s + (vertex == 11))

        extend(None, set(LABELS) - {3, 11}, 0, 0)
        profiles.append(tuple(counts[k] for k in sorted(counts)))
    if profiles != [(77, 60, 12, 54, 48, 12), (69, 54, 12, 59, 50, 12)]:
        raise ValueError(profiles)
    print('explicit 496 witness run coefficients by row:', profiles)


def main():
    check_496()
    profiles = Counter()
    admitted = 0
    for arcs in completions():
        pairs = [(i, j) for i, j in RECEIVERS
                 if bounded_visits(arcs, i, j) and bounded_visits(arcs, j, i)]
        if pairs:
            admitted += 1
        flipped = (arcs - {(4, 5)}) | {(5, 4)}
        for i, j in pairs:
            profiles[coefficients(arcs, i, j), coefficients(flipped, i, j)] += 1

    persistent = sum(count for (p, q), count in profiles.items()
                     if abs(p[0] - q[0]) == 2 and p[1:] == q[1:])
    if (admitted, sum(profiles.values()), persistent) != (880, 992, 0):
        raise ValueError((admitted, sum(profiles.values()), persistent))
    print(f'{1 << len(FREE)} completions; {admitted} admit a pair; {sum(profiles.values())} marked pairs')
    print(f'{persistent} marked pairs retain unit half-gain at all positive lengths')
    for exponent in (3, 5, 7, 13, 17, 19, 31, 61):
        target = (2**exponent - 1) * 2**(exponent - 1)
        count = sum(weight for (p, q), weight in profiles.items() for _ in crosses(target, p, q))
        if count != (8 if exponent == 3 else 0):
            raise ValueError((exponent, count))
        print(f'exponent {exponent}: {count} labeled completion, receiver-pair, length choices')


if __name__ == '__main__':
    main()
