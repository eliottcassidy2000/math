"""Exact sign-kernel tests for TRIANGLE-METRICS.md; Python 3.10+, no dependencies."""
from itertools import product
from math import prod


def paley_kernel(factors, signs):
    """Positive differences for the indicated cyclic chain, largest quotient first."""
    n = prod(factors)
    positives = 0
    for x in range(1, n):
        reduced = x
        for p, sign in zip(factors, signs):
            residue = reduced % p
            if residue:
                square = pow(residue, (p - 1) // 2, p) == 1
                if square == (sign == 1):
                    positives |= 1 << x
                break
            reduced //= p
    return positives


def kernel_distances(n, positives):
    """D(0,j) = m minus the number of common out-neighbors."""
    vertices = (1 << n) - 1
    return [n // 2 - (positives & (((positives << j) & vertices) |
                                    (positives >> (n - j)))).bit_count()
            for j in range(n)]


def ultrametric(distances):
    """The distinct balls about zero must all be subgroups of the cyclic group."""
    n = len(distances)
    for r in set(distances):
        ball = {x for x, d in enumerate(distances) if d <= r}
        order = len(ball)
        if n % order or ball != set(range(0, n, n // order)):
            return False
    return True


def all_ultrametric_kernels(n):
    m = n // 2
    out = set()
    for signs in range(1 << m):
        positives = sum(1 << (j if signs & (1 << (j - 1)) else n - j)
                        for j in range(1, m + 1))
        if ultrametric(kernel_distances(n, positives)):
            out.add(positives)
    return out


def tower_checks(factors):
    n = prod(factors)
    kernels = set()
    for signs in product((-1, 1), repeat=len(factors)):
        positives = paley_kernel(factors, signs)
        distances = kernel_distances(n, positives)
        assert ultrametric(distances)
        for x in range(1, n):
            reduced, block_size = x, n
            for p in factors:
                block_size //= p
                if reduced % p:
                    assert distances[x] == block_size * ((p + 1) // 4)
                    break
                reduced //= p
        kernels.add(positives)
    assert len(kernels) == 1 << len(factors)
    return kernels


def main():
    chains = {3: [(3,)], 5: [], 7: [(7,)], 9: [(3, 3)], 11: [(11,)],
              13: [], 15: [], 17: [], 19: [(19,)], 21: [(3, 7), (7, 3)],
              25: [], 27: [(3, 3, 3)], 33: [(3, 11), (11, 3)]}
    for n, lists in chains.items():
        predicted = set()
        for factors in lists:
            predicted.update(tower_checks(factors))
        actual = all_ultrametric_kernels(n)
        assert actual == predicted, n
        print(f'C{n}: {len(actual)} ultrametric kernels in {1 << (n // 2)}')
    for factors in [(3,) * 4, (3,) * 5, (7, 7), (3, 7, 3), (7, 19)]:
        tower_checks(factors)
    mixed = set()
    for factors in [(3, 3, 7), (3, 7, 3), (7, 3, 3)]:
        signed = tower_checks(factors)
        assert signed.isdisjoint(mixed)
        mixed.update(signed)
    assert len(mixed) == 24
    n = 19
    paley = kernel_distances(n, paley_kernel((n,), (1,)))
    carousel = kernel_distances(n, sum(1 << j for j in range(1, (n + 1) // 2)))
    assert set(paley[1:]) == {5}
    assert carousel == [min(j, n - j) for j in range(n)] and not ultrametric(carousel)
    print('C19: Paley distance 5; carousel distances 1 through 9')


if __name__ == '__main__':
    main()
