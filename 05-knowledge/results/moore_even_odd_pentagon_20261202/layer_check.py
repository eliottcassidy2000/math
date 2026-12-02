"""Permutation controls for the layer signs and exact fifth-root obstruction."""
from collections import Counter
from itertools import permutations
from math import factorial, prod


def lift_count(n, require_rotation):
    counts = [1] + [0] * n
    for part in range(1, n + 1):
        step = 5 * part if require_rotation and part % 5 == 0 else part
        for k in range(step, n + 1):
            counts[k] += counts[k - step]
    return counts[n]


def cycle_type(image):
    unseen = set(range(len(image)))
    lengths = []
    while unseen:
        start = unseen.pop()
        x, length = image[start], 1
        while x != start:
            unseen.remove(x)
            x = image[x]
            length += 1
        lengths.append(length)
    return tuple(sorted(lengths))


def test_roots():
    for n in range(1, 9):
        types = set()
        fifth_powers = set()
        for image in permutations(range(n)):
            types.add(cycle_type(image))
            power = list(range(n))
            for _ in range(5):
                power = [image[i] for i in power]
            fifth_powers.add(cycle_type(power))
        criterion = {t for t in types if all(k % 5 or v % 5 == 0
                                             for k, v in Counter(t).items())}
        assert criterion == fifth_powers
        assert len(criterion) == lift_count(n, True)


def check_layers():
    # Build oriented cycles and spokes and test explicit generators as vertex maps.
    for lengths in [(1,), (2,), (1, 2, 2), (5,), (5,)*5, (55,), (1,)*55]:
        total = sum(lengths)
        centers = [(-1, i) for i in range(5)]
        edges = {(centers[i], centers[(i+1) % 5]) for i in range(5)}
        for h, length in enumerate(lengths):
            for k in range(5 * length):
                edges.add(((h, k), (h, (k+1) % (5 * length))))
                edges.add((centers[2*k % 5], (h, k)))
        assert len(edges) == 5 + 10 * total
        for direction in (-1, 1):
            for shift in (0, 2):
                def action(vertex):
                    h, k = vertex
                    if h == -1:
                        return h, (direction*k + 2*shift) % 5
                    return h, (direction*k + shift) % (5*lengths[h])
                mapped = {(action(a), action(b)) for a, b in edges}
                flips = len(mapped - edges)
                assert all((a, b) in edges or (b, a) in edges for a, b in mapped)
                assert flips == (5*(1+total) if direction == -1 else 0)
        orders = Counter(lengths)
        group = 10 * prod(k**a * factorial(a) for k, a in orders.items())
        if len(lengths) <= 5:
            print(f'cycle lengths {lengths}: marked group order {group}, reflection sign {(-1)**(1+total)}')
    test_roots()
    all_types, liftable = lift_count(55, False), lift_count(55, True)
    print(f'55 sheets: {liftable} of {all_types} abstract types lift order-five rotation; '
          f'{all_types-liftable} excluded if that symmetry is required')


if __name__ == '__main__':
    check_layers()
