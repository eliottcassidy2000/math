"""Least actual tournament counts containing the seven abstract 7/21 cycle catalogues."""
from itertools import combinations, permutations
from subprocess import check_output

# A degree sequence identifies each of these disjointness graphs on the marked cycles.
TYPES = {
    (0, 0, 0): 'K3',
    (1, 1, 1, 3): 'K3 + singleton',
    (1, 1, 2, 2): 'P4',
    (0, 0, 0, 1, 1, 2): 'K6 minus adjacent edges',
    (0, 0, 1, 1, 1, 1): 'K6 minus disjoint edges',
    (0,) * 6 + (1, 1): 'K8 minus edge',
    (0,) * 10: 'K10',
}


def odd_cycle_supports(n, word):
    arcs = set()
    for (u, v), bit in zip(combinations(range(n), 2), word, strict=True):
        arcs.add((u, v) if bit == '1' else (v, u))
    cycles = []
    for k in range(3, n + 1, 2):
        for u, *rest in combinations(range(n), k):
            support = (1 << u) + sum(1 << v for v in rest)
            for order in permutations(rest):
                walk = (u, *order, u)
                if all(pair in arcs for pair in zip(walk, walk[1:])):
                    cycles.append(support)
    return cycles


def search():
    best = {}
    for n in range(3, 8):
        for word in check_output(['gentourng', '-q', str(n)], text=True).splitlines():
            cycles = odd_cycle_supports(n, word)
            disjoint = [sum(1 << j for j, t in enumerate(cycles) if not s & t)
                        for s in cycles]
            height = 1 + 2 * len(cycles) + 2 * sum(mask.bit_count() for mask in disjoint)
            for degrees, name in TYPES.items():
                if height > 45 or (name in best and (height, n) >= best[name][:2]):
                    continue
                for indices in combinations(range(len(cycles)), len(degrees)):
                    chosen = sum(1 << i for i in indices)
                    if sorted((chosen & disjoint[i]).bit_count() for i in indices) == list(degrees):
                        best[name] = (height, n, word, indices)
                        break
    for name in TYPES.values():
        print(name, best.get(name))


if __name__ == '__main__':
    search()
