"""Check the physical arcs, and optionally group the order-ten census by isomorphism."""
from collections import Counter
from itertools import combinations, permutations, product
from pathlib import Path
import sys


def height(rows):
    n = len(rows)
    full = (1 << n) - 1
    ending = [[0] * n for _ in range(full + 1)]
    for v in range(n):
        ending[1 << v][v] = 1
    for mask in range(1, full):
        for v, multiplicity in enumerate(ending[mask]):
            if not multiplicity:
                continue
            choices = rows[v] & ~mask
            while choices:
                bit = choices & -choices
                ending[mask | bit][bit.bit_length() - 1] += multiplicity
                choices ^= bit
    return sum(ending[-1])


def flip(rows, edge):
    rows = list(rows)
    i, j = edge
    rows[i] ^= 1 << j
    rows[j] ^= 1 << i
    return tuple(rows)


def canonical(rows):
    scores = [row.bit_count() for row in rows]
    groups = [[i for i, s in enumerate(scores) if s == score] for score in sorted(set(scores))]
    forms = []
    for blocks in product(*(permutations(g) for g in groups)):
        order = sum(blocks, ())
        forms.append(tuple((rows[i] >> j) & 1 for i, j in combinations(order, 2)))
    return min(forms)


def main():
    center = (894, 508, 504, 944, 224, 448, 392, 769, 16, 374)
    lo, hi = (3, 7), (2, 3)
    assert [height(a) for a in (flip(center, lo), center, flip(center, hi),
                                flip(flip(center, lo), hi))] == [1647, 1701, 1755, 1757]
    neighbors = {edge: height(flip(center, edge)) for edge in combinations(range(10), 2)}
    assert [edge for edge, h in neighbors.items() if h == 1647] == [lo]
    assert [edge for edge, h in neighbors.items() if h == 1755] == [hi, (2, 7)]
    other = flip(center, (2, 7))
    assert height(flip(other, lo)) == 1673
    dual = tuple(1023 ^ (1 << i) ^ r for i, r in enumerate(other))
    assert canonical(flip(center, hi)) not in (canonical(other), canonical(dual))
    for rows, edge, target in [
        ((114, 60, 25, 17, 32, 76, 158, 63), (1, 2), 183),
        ((14, 116, 8, 18, 37, 77, 157, 63), (0, 5), 195),
    ]:
        assert height(rows) == 189 and height(flip(rows, edge)) == target
    print("common 1701 exits and separate 189 exits confirmed")
    if len(sys.argv) == 2:
        counts = Counter()
        representatives = {}
        for line in Path(sys.argv[1]).read_text().splitlines():
            if line[:1].isdigit() and " left " in line:
                rows = tuple(map(int, line.split(" left ")[0].split()))
                key = canonical(rows)
                counts[key] += 1
                representatives[key] = rows
        keys = set(counts)
        assert sorted(counts.values()) == [10, 10] and canonical(center) in keys
        for key, rows in representatives.items():
            dual = tuple(((1 << len(rows)) - 1) ^ (1 << i) ^ r for i, r in enumerate(rows))
            assert canonical(dual) in keys - {key}
            print("rows", rows, "presentations", counts[key], "self-converse", canonical(dual) == key)
        print("ordinary classes", len(keys))


if __name__ == "__main__":
    main()
