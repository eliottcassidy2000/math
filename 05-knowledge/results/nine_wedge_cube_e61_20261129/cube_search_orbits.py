"""Express all rooted-matching squares as physical pairs on one representative per bottom."""
from collections import defaultdict
from itertools import combinations, permutations, product
from pathlib import Path
import sys


def canonical_pairs(n, word, marked):
    edges = list(combinations(range(n), 2))
    outgoing = [set() for _ in range(n)]
    for (i, j), bit in zip(edges, word):
        if bit == "0":
            i, j = j, i
        outgoing[i].add(j)
    # Stable vertex colors reduce the list of permutations. Exhaustively minimize
    # within the remaining cells, retaining every image of the marked pair.
    colors = [0] * n
    while True:
        cells = [[v for v in range(n) if colors[v] == c] for c in sorted(set(colors))]
        keys = [(colors[v], tuple(sum(w in outgoing[v] for w in cell) for cell in cells))
                for v in range(n)]
        palette = sorted(set(keys))
        if len(palette) == len(cells):
            break
        colors = [palette.index(key) for key in keys]
    least = None
    images = set()
    for parts in product(*(permutations(cell) for cell in cells)):
        p = tuple(v for part in parts for v in part)
        image = "".join("1" if p[j] in outgoing[p[i]] else "0" for i, j in edges)
        if least is None or image < least:
            least, images = image, set()
        if image == least:
            inverse = {v: i for i, v in enumerate(p)}
            pair = [edges.index(tuple(sorted((inverse[i], inverse[j])))) for i, j in marked]
            images.add(tuple(sorted(pair)))
    return least, images


def summarize(source):
    squares = defaultdict(set)
    for row in Path(source).read_text().splitlines():
        if not row.startswith("S "):
            continue
        _, order, h, word, a, b = row.split()
        n = int(order)
        edges = list(combinations(range(n), 2))
        least, images = canonical_pairs(n, word, (edges[int(a)], edges[int(b)]))
        squares[n, int(h), least].update(images)
    for (n, h, word), pairs in sorted(squares.items()):
        for a, b in sorted(pairs):
            print("S", n, h, word, a, b)
    print("# bottom classes", len(squares), "marked pairs", sum(map(len, squares.values())))


if __name__ == "__main__":
    summarize(sys.argv[1])
