"""Exact controls for the torsion intervals, matching projections and binary models."""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import prod


def intervals_and_torsion():
    rows = {
        (1,): (5, 6), (2,): (1, 2), (3,): (1, 3), (4,): (1, 4),
        (5,): (1, 6), (6,): (1, 6), (7,): (1, 12), (8,): (1, 12),
        (9,): (1, 18), (10,): (1, 18), (12,): (1, 24),
        (2, 2): (1, 3), (2, 4): (1, 6), (2, 6): (1, 12), (2, 8): (1, 24),
    }
    sizes, thresholds, admissible = Counter(), Counter(), {}
    for group, frac in rows.items():
        h = Fraction(*frac)
        sockets = 1 + 2 * (12*h // 1)
        bound = 1 + (24*h // 1)
        assert sockets == bound - (bound % 2 == 0)
        sizes[sockets] += 1
        thresholds[bound] += 1
        points = list(product(*(range(m) for m in group)))
        zero = (0,) * len(group)
        double = {p: tuple(2*x % m for x, m in zip(p, group)) for p in points}
        good = [p for p in points if double[p] == zero and p not in double.values()]
        if good:
            admissible[group] = len(good)
    assert sorted(sizes.items()) == [(1,4),(3,3),(5,3),(7,1),(9,2),(13,1),(21,1)]
    assert (sum(sizes.elements()), sum(sizes)) == (87, 59)
    assert (sum(thresholds.elements()), sum(thresholds)) == (91, 60)
    assert admissible == {(2,):1, (6,):1, (10,):1, (2,2):3,
                          (2,4):2, (2,6):3, (2,8):2}
    print("weighted / distinct:", sum(sizes.elements()), sum(sizes))
    print("admissible torsion translations:", sum(admissible.values()), "on", len(admissible), "types")


def matchings(vertices):
    if not vertices:
        yield []
        return
    a, *rest = vertices
    for i, b in enumerate(rest):
        for other in matchings(rest[:i] + rest[i+1:]):
            yield [(a, b)] + other


@lru_cache(None)
def color_arrays(degrees):
    if not degrees:
        return 1
    first, *remaining = degrees

    def distribute(index, left, ways):
        if index == len(remaining):
            if left % 2:
                return 0
            residual = tuple(sorted(d for d in remaining if d))
            return ways * (1 + left // 2) * color_arrays(residual)
        capacity = remaining[index]
        total = 0
        for used in range(min(left, capacity) + 1):
            remaining[index] = capacity - used
            total += distribute(index + 1, left - used, ways * (used + 1))
        remaining[index] = capacity
        return total

    return distribute(0, first, 1)


def check_multigraphs():
    full = (1,)*5 + (3,)*3 + (5,)*3 + (7,9,9,13,21)
    reduced = (1,1,3,5,7,9,13,21)
    full_rows = ['000000000000001','00000000010000','0000000000100','000000000001',
                 '00001000000','1000000002','000000002','00001011','1000022',
                 '000102','00122','2022','222','22','2']
    reduced_rows = ['0000100','000010','00012','0014','025','35','5']
    for sequence, rows, bound, expected in [
            (full,full_rows,2,178056210161987755090876017520128),
            (reduced,reduced_rows,5,306064180108448)]:
        degrees = [0]*len(sequence)
        for i, row in enumerate(rows):
            assert len(row) == len(sequence)-i-1
            for j, char in enumerate(row, i+1):
                degrees[i] += int(char)
                degrees[j] += int(char)
        assert tuple(degrees) == sequence and max(int(c) for row in rows for c in row) == bound
        assert color_arrays(sequence) == expected
        print(len(sequence), 'named vertices:', expected, 'colored multiplicity arrays')
    # Direct four-socket diagrams grouped by the two named vertices.
    arrays = set()
    for edges in matchings(list(range(4))):
        for colors in product(range(2),repeat=2):
            arrays.add(tuple(sorted((a//2,b//2,c) for (a,b),c in zip(edges,colors))))
    assert len(arrays) == color_arrays((2,2))


def check_elimination():
    counts = defaultdict(Counter)
    for edges in matchings(list(range(8))):
        for bits in product(range(2), repeat=4):
            mates = {}
            for (a, b), c in zip(edges, bits):
                mates[a] = b, c
                mates[b] = a, c
            loops = [0, 0]
            for u, v in [(7, 6), (5, 4)]:
                a, ca = mates.pop(u)
                b, cb = mates.pop(v)
                if a == v:
                    loops[ca] += 1
                else:
                    mates[a] = b, ca ^ cb
                    mates[b] = a, ca ^ cb
            target = tuple(sorted((a, b, c) for a, (b,c) in mates.items() if a < b))
            counts[target][tuple(loops)] += 1
    # (8+u+v)(12+u+v), for each retained four-socket diagram.
    per_target = {(0,0):96, (1,0):20, (0,1):20, (2,0):1, (0,2):1, (1,1):2}
    assert len(counts) == 12 and all(c == per_target for c in counts.values())
    print("Elimination:", len(counts), "four-socket colored outputs with", sum(per_target.values()), "lifts each")


def check_binary_models():
    for n in range(3, 8):
        chords = [(a,b) for a,b in combinations(range(n), 2) if b-a > 1]
        mirror = [chords.index((n-1-b, n-1-a)) for a,b in chords]
        all_bits = (1 << len(chords)) - 1
        # Two natural partitions: one block, and one block per chord length.
        for block_id in ([0]*len(chords), [b-a for a,b in chords]):
            blocks = [[j for j,k in enumerate(block_id) if k == label] for label in sorted(set(block_id))]
            masks = [sum(1 << j for j in block) for block in blocks]
            full, blue = Counter(), Counter()
            for x in range(all_bits + 1):
                rx = sum((1 << j) for j,i in enumerate(mirror) if x & (1 << i))
                y = all_bits ^ x
                pair = tuple((bool(mask & x), bool(mask & y)) for mask in masks)
                full[pair] += 1
                if x == rx:
                    blue[pair] += 1
            for subset in product(product(range(2), repeat=2), repeat=len(blocks)):
                for obs, dimensions in (
                    (full, [len(b) for b in blocks]),
                    (blue, [sum(i <= mirror[i] for i in b) for b in blocks]),
                ):
                    factors = [((0,1),(1,2**dim-2))[s][t] for (s,t),dim in zip(subset, dimensions)]
                    assert obs[subset] == prod(factors)
    print("All full and blue incidence matrices verified at n=3,...,7.")


if __name__ == "__main__":
    intervals_and_torsion()
    check_multigraphs()
    check_elimination()
    check_binary_models()
