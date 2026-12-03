"""Signed Petersen orbit and its complement in the two labelling parities."""

from itertools import combinations
from math import factorial


def parity_sign(value):
    return -1 if value.bit_count() % 2 else 1


def signed_orbit(initial, edges):
    index = {edge: i for i, edge in enumerate(edges)}
    generators = []
    for j in range(9):
        p = list(range(10))
        p[j], p[j + 1] = p[j + 1], p[j]
        new_indices = [index[tuple(sorted((p[a], p[b])))] for a, b in edges]
        tables = []
        for start in range(0, len(edges), 8):
            chunk = new_indices[start : start + 8]
            tables.append([
                sum(1 << dest for bit, dest in enumerate(chunk) if byte >> bit & 1)
                for byte in range(256)
            ])
        generators.append((index[j, j + 1], tables))

    signs = {initial: 1}
    queue = [initial]
    for current in queue:
        for edge, tables in generators:
            image = sum(table[current >> (8 * i) & 255] for i, table in enumerate(tables))
            sign = signs[current] * parity_sign(current & (1 << edge))
            if image in signs:
                assert signs[image] == sign
            else:
                signs[image] = sign
                queue.append(image)
    return signs


def main():
    sites = list(combinations(range(5), 2))
    edges = list(combinations(range(len(sites)), 2))
    graph = sum(1 << i for i, (a, b) in enumerate(edges) if set(sites[a]).isdisjoint(sites[b]))
    complete = (1 << len(edges)) - 1
    signs = signed_orbit(graph, edges)
    assert len(signs) == factorial(10) // factorial(5) == 30240

    # Ground transposition (0 1) fixes both supports, with opposite orientation signs.
    transposition = (1, 0, 2, 3, 4)
    site_image = [sites.index(tuple(sorted((transposition[i], transposition[j])))) for i, j in sites]
    inversions = sum(1 << e for e, (a, b) in enumerate(edges) if site_image[a] > site_image[b])
    image = sum(1 << edges.index(tuple(sorted((site_image[a], site_image[b]))))
                for e, (a, b) in enumerate(edges) if graph >> e & 1)
    assert image == graph and parity_sign(graph & inversions) == 1
    assert parity_sign((complete ^ graph) & inversions) == -1

    signed_sums = []
    for tournament in (0x123456789ab, complete ^ 0x123456789ab):
        direct = sum(sign * parity_sign(support & tournament) for support, sign in signs.items())
        dual = sum(sign * parity_sign((complete ^ support) & tournament)
                   for support, sign in signs.items())
        assert dual == parity_sign(tournament) * direct
        signed_sums.append((direct, dual))
    assert [a for a, _ in signed_sums] == [-192, 192]
    assert signed_sums[0][1] == signed_sums[1][1]
    print(f"{len(signs)} supports; (Petersen, alternating complement) sums {signed_sums}")


if __name__ == "__main__":
    main()
