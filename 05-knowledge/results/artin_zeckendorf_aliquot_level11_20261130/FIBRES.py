"""Independent recurrence check of the static packing coordinates in FIBRES.md."""

from collections import defaultdict
from itertools import combinations, product

from DIGITS_check import observations


def packings(colours, modulus, length):
    current, following = 1, 1 + colours
    values = []
    for _ in range(length):
        values.append(current)
        current, following = following % modulus, (3 * following + (colours - 2) * current) % modulus
    return values


def symmetric_coordinates(aliquot, hecke):
    """Store an odd power sum as its coefficient of the quadratic generator d."""
    norm = 3 * (1 + 2 * aliquot) % 7
    current, following = 2, hecke % 7
    for j in range(10):
        factor = 3 if j % 2 == 0 else 1
        current, following = following, (factor * hecke * following + norm * current) % 7
    return -following % 7, (3 * following**2 + 4 * pow(norm, 11, 7)) % 7


def check_depth(depth):
    modulus = 7 ** depth
    scale = modulus // 7
    period = 48 * scale
    hecke, aliquot = observations(modulus, period)
    plain = packings(1, modulus, period)
    three = packings(3, 7, period)
    four = packings(4, 7, period)
    coords = list(zip(four, [(-4 * (3 * p + q)) % 7
                             for p, q in zip(four, [1] + four[:-1])]))
    mixed = {(s, a % 7, x < y) for s, a, (x, y) in zip(aliquot, hecke, coords)}
    assert len(mixed) == period
    for s, a, (x, y) in zip(aliquot[:48], hecke[:48], coords[:48]):
        assert symmetric_coordinates(s % 7, a % 7) == ((x + y) % 7, (x - y)**2 % 7)
    layer = {coords[m] for m in range(scale - 1, period, scale)}
    assert layer == set(product(range(7), repeat=2)) - {(0, 0)}

    fibres = defaultdict(list)
    for m, reading in enumerate(zip(hecke, aliquot)):
        fibres[reading].append(m)

    unresolved, edges = [], set()
    for fibre in fibres.values():
        if len(fibre) == 1:
            continue
        m, n = fibre
        x, y = coords[m]
        assert x != y and coords[n] == (y, x)
        edges.add(tuple(sorted((x, y))))
        assert three[m] != three[n]
        if plain[m] == plain[n]:
            assert n - m == 24 * scale
            unresolved.append((m, n))
    assert edges == set(combinations(range(7), 2)) and len(unresolved) == 3
    if depth == 1:
        assert coords[61 % period] == (1, 2) and coords[25] == (2, 1)
    print(f"Modulo {modulus}: {period} phases, 21 distinct K7 edges,"
          " 3 uncoloured ties, all resolved by the static bit.")


if __name__ == "__main__":
    for b in range(1, 5):
        check_depth(b)
