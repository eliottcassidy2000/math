"""The two arithmetic edge sets on the Monster/Baby Monster valuation labels."""

from itertools import combinations
from math import isqrt


def edge(a, b):
    return tuple(sorted((a, b)))


def square_edges(labels, shift):
    return {
        edge(a, b)
        for a, b in combinations(sorted(labels), 2)
        if isqrt(a + b + shift) ** 2 == a + b + shift
    }


def valuation_edges(labels, exponents):
    return {edge(p, e) for p, e in exponents.items() if p in labels and e in labels}


def cycle_edges(word):
    return {edge(a, b) for a, b in zip(word, word[1:] + word[:1])}


def contracted_edges(edges, blocks):
    label = {v: i for i, block in enumerate(blocks) for v in block}
    return {edge(label[a], label[b]) for a, b in edges if label[a] != label[b]}


def path_count(vertices, arcs):
    """Count Hamilton paths by the final vertex and visited subset."""
    size = len(vertices)
    counts = [[0] * size for _ in range(1 << size)]
    for i in range(size):
        counts[1 << i][i] = 1
    for mask, row in enumerate(counts):
        for i, value in enumerate(row):
            if value:
                for j in range(size):
                    if not mask & (1 << j) and (vertices[i], vertices[j]) in arcs:
                        counts[mask | (1 << j)][j] += value
    return sum(counts[-1])


def clone_thirteen(size, arcs):
    vertices = [(v, i) for v in (2, 3, 4, 5, 7, 11, 13)
                for i in range(size if v == 13 else 1)]
    extension = {(a, b) for a in vertices for b in vertices
                 if (a[0], b[0]) in arcs or (a[0] == b[0] and a[1] < b[1])}
    return path_count(vertices, extension)


def main():
    ratio_valuations = {2: 5, 3: 7, 5: 3, 7: 4, 11: 1, 13: 2}
    spine = (13, 2, 5, 3, 7, 4)
    labels = set(spine) | {11}
    valuation = valuation_edges(labels, ratio_valuations)
    square = square_edges(labels, ratio_valuations[11])
    both = {(2, 13), (3, 5)}
    bridge = {(4, 11), (11, 13)}
    if square != both | bridge or valuation & square != both:
        raise ValueError((valuation, square))
    union = valuation | square
    if union != cycle_edges(spine + (11,)):
        raise ValueError(union)
    block_lists = (
        ((4, 11, 13), (2,), (5,), (3,), (7,)),
        ((13, 2), (5, 3), (7,), (4,), (11,)),
    )
    for blocks in block_lists:
        if contracted_edges(union, blocks) != cycle_edges(tuple(range(5))):
            raise ValueError(blocks)
    paired_levels = {edge(h, 1 + 12 // (h - 1)) for h in spine}
    if paired_levels - union != {(4, 5)}:
        raise ValueError(paired_levels)
    # The 2A class index divides the order ratio by two.
    index_valuations = {**ratio_valuations, 2: 4}
    index_union = valuation_edges(labels, index_valuations) | square
    if index_union != cycle_edges((4, 11, 13, 2)) | {(4, 7), (3, 7), (3, 5)}:
        raise ValueError(index_union)
    print("valuation edges", sorted(valuation))
    print("offset-one square edges", sorted(square))
    print("two pentagon quotients", block_lists)
    print("2A index gives a quadrilateral with a three-edge tail")
    # Each row gives the entire outneighborhood at its label.
    out = {2: (3, 4, 7, 13), 3: (5,), 4: (3, 5, 7), 5: (2, 7),
           7: (3,), 11: (2, 3, 4, 5, 7), 13: (3, 4, 5, 7, 11)}
    arcs = {(a, b) for a, row in out.items() for b in row}
    if len(arcs) != 21 or any((b, a) in arcs for a, b in arcs):
        raise ValueError("orientation")
    after = (arcs - {(4, 5)}) | {(5, 4)}
    for size in (1, 2, 3):
        result = (clone_thirteen(size, arcs), clone_thirteen(size, after))
        if result != (15 * 2**size - 3, 15 * 2**size - 1):
            raise ValueError(result)
        print(f"thirteen block size {size}: {result}")


if __name__ == "__main__":
    main()
