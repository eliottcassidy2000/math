"""Check the physical six-cycles, leaf votes and independent ranks at every small-model root."""
from collections import Counter
from itertools import combinations, product

from contacts_check import graph, hoffman_singleton


def binary_rank(rows):
    basis = {}
    for row in rows:
        while row:
            lead = row.bit_length() - 1
            if lead not in basis:
                basis[lead] = row
                break
            row ^= basis[lead]
    return len(basis)


def root_check(adj, v):
    heads = sorted(adj[v])
    leaves = {i: adj[i] - {v} for i in heads}
    owner = {x: i for i in heads for x in leaves[i]}
    physical = sorted((x, y) for x in owner for y in adj[x] if y in owner and x < y)
    leaf_rows = Counter()
    interface_rows = Counter()
    for pos, (x, y) in enumerate(physical):
        leaf_rows[x] |= 1 << pos
        leaf_rows[y] |= 1 << pos
        interface_rows[tuple(sorted((owner[x], owner[y])))] |= 1 << pos
    checks = list(leaf_rows.values()) + list(interface_rows.values())
    kernel = len(physical) - binary_rank(checks)
    image = binary_rank(checks) - binary_rank(leaf_rows.values())

    votes = Counter()
    for triple in combinations(heads, 3):
        active = set.union(*(leaves[i] for i in triple))
        while active:
            first = active.pop()
            component = {first}
            stack = [first]
            while stack:
                fresh = adj[stack.pop()] & active
                active -= fresh
                component |= fresh
                stack.extend(fresh)
            if len(component) == 6:
                for x in component:
                    for y in adj[x] & component:
                        if x < y:
                            votes[x, y] += 1
    f = len(heads)-2
    assert all(votes[edge] == f for edge in physical)
    word = sum((votes[e] % 2) << j for j, e in enumerate(physical))
    assert all((word & check).bit_count() % 2 == 0 for check in checks)
    return len(physical), image, kernel


if __name__ == '__main__':
    models = [
        (graph(list(combinations(range(5), 2)), lambda u, v: not set(u) & set(v)), (6, 0, 1)),
        (graph(list(product(range(2), range(5), range(5))), hoffman_singleton), (126, 15, 70)),
    ]
    for model, expected in models:
        signatures = Counter(root_check(model, root) for root in range(len(model)))
        assert signatures == {expected: len(model)}
        print(f'{len(model)} roots, (leaf edges, image rank, kernel rank): {expected}')
    assert 89376 - 3192 + 1 - (1596 - 57 + 1) == 84645
    print('3250-vertex parameters: 84645-dimensional kernel; 4731 independent checks')
