"""Integer checks for the shell stabilizers in GEOMETRY.md (Python 3.8+)."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import factorial, prod


def popcount(x):
    return bin(x).count("1")


def block_columns(kind, t):
    columns = []
    for v in range(1, 8):
        if kind == "line":
            multiplicity = 4 if v == 4 else 2
        else:
            multiplicity = 4 - popcount(v)
        columns.extend([v] * (t * multiplicity))
    return columns


def generator_columns(kinds, scales, mark=3):
    columns = []
    shared = 0
    for j, (kind, t) in enumerate(zip(kinds, scales)):
        columns.extend(v << (3 * j) for v in block_columns(kind, t))
        shared |= mark << (3 * j)
    return columns + [shared]


def message_words(columns, k):
    rows = [sum((v >> j & 1) << i for i, v in enumerate(columns))
            for j in range(k)]
    words = [0]
    for row in rows:
        words += [word ^ row for word in words]
    return words


def basis(vectors):
    pivots = {}
    for v in vectors:
        while v:
            i = v.bit_length() - 1
            if i in pivots:
                v ^= pivots[i]
            else:
                pivots[i] = v
                break
    return tuple(pivots.values())


def span(rows):
    result = [0]
    for row in rows:
        result += [word ^ row for word in result]
    return set(result)


def swap(word, p, q):
    if (word >> p ^ word >> q) & 1:
        return word ^ (1 << p) ^ (1 << q)
    return word


def coordinate_automorphisms(rows, n):
    """Enumerate the row-space basis changes, then permute repeated columns."""
    k = len(rows)
    columns = Counter(sum(((row >> j) & 1) << i for i, row in enumerate(rows))
                      for j in range(n))
    stabilizer = 0
    for images in permutations(range(1, 2**k), k):
        if len(basis(images)) < k:
            continue
        image_map = [0]
        for image in images:
            image_map += [v ^ image for v in image_map]
        if all(columns[v] == columns[image_map[v]] for v in columns):
            stabilizer += 1
    return stabilizer * prod(factorial(m) for m in columns.values())


def short_lattice_vectors(words, n):
    """All lattice vectors through squared norm ten for these length-17 codes."""
    by_norm = {0: {tuple([0] * n)}}
    for count in (1, 2):
        for positions in combinations(range(n), count):
            for signs in product((-2, 2), repeat=count):
                vector = [0] * n
                for pos, sign in zip(positions, signs):
                    vector[pos] = sign
                by_norm.setdefault(4 * count, set()).add(tuple(vector))
    for word in words[1:]:
        positions = [i for i in range(n) if word >> i & 1]
        weight = len(positions)
        assert weight >= 8
        if weight <= 10:
            for signs in product((-1, 1), repeat=weight):
                vector = [0] * n
                for pos, sign in zip(positions, signs):
                    vector[pos] = sign
                by_norm.setdefault(weight, set()).add(tuple(vector))
    return by_norm


def check_single_block():
    sizes = []
    automorphisms = []
    for kind in ("line", "basis"):
        columns = generator_columns([kind], [1])
        words = message_words(columns, 3)
        shells = short_lattice_vectors(words, len(columns))
        sizes.append({s: len(shell) for s, shell in shells.items()})
        p, q = columns.index(1), columns.index(5)
        if kind == "line":
            for s in (4, 8, 9, 10):
                def transposed(v):
                    out = list(v)
                    out[p], out[q] = out[q], out[p]
                    return tuple(out)
                preserves = all(transposed(v) in shells[s] for v in shells[s])
                assert preserves == (s < 10)
        orders = []
        for s in (4, 8, 9, 10):
            rows = basis(word for word in words if popcount(word) <= s)
            orders.append(coordinate_automorphisms(rows, len(columns)))
        automorphisms.append(orders)
    assert sizes[0] == sizes[1]
    assert automorphisms[0][-2] > automorphisms[0][-1]
    assert automorphisms[1][-2] == automorphisms[1][-1]
    print("17-dimensional shell sizes:", sorted(sizes[0].items()))
    print("Coordinate group orders through norms 4, 8, 9, 10:", automorphisms)

    bad_mark = [message_words(generator_columns([kind], [1], mark=4), 3)
                for kind in ("line", "basis")]
    assert [sum(popcount(w) == 8 for w in code) for code in bad_mark] == [3, 2]


def check_multiblock(max_blocks, weighted=False):
    for r in range(1, max_blocks + 1):
        scales = [1] * r if weighted else list(range(1, 2 * r, 2))
        coefficients = [16*r + j + 1 for j in range(r)] if weighted else [1] * r
        block_masks = []
        next_bit = 0
        for t in scales:
            block_masks.append(((1 << (16*t)) - 1) << next_bit)
            next_bit += 16*t
        common_counts = None
        patterns = set()
        for kinds in product(("line", "basis"), repeat=r):
            columns = generator_columns(kinds, scales)
            words = message_words(columns, 3 * r)
            if weighted:
                weights = [sum(a * popcount(w & mask) for a, mask in
                               zip(coefficients, block_masks)) + 16*r*(w >> next_bit)
                           for w in words]
            else:
                weights = [popcount(w) for w in words]
            counts = Counter(weights)
            if common_counts is None:
                common_counts = counts
            assert counts == common_counts
            drops = []
            for j, t in enumerate(scales):
                s = 10 * t * coefficients[j]
                spaces = []
                for limit in (s - 1, s):
                    spaces.append(span(basis(w for w, h in zip(words, weights) if h <= limit)))
                before, after = spaces
                if kinds[j] == "line":
                    p = columns.index(1 << (3 * j))
                    q = columns.index(5 << (3 * j))
                    assert len(after) == 2 * len(before)
                    assert all(swap(w, p, q) in before for w in before)
                    assert any(swap(w, p, q) not in after for w in after)
                    drops.append(s)
                else:
                    assert before == after
            patterns.add(tuple(drops))
        assert len(patterns) == 2**r
        print(f"r={r}, dimension={next_bit+1}, {len(patterns)} distinct patterns, "
              f"{8**r} codewords per lattice")


def check_order_growth():
    for t in range(2, 11):
        orders = []
        for kind in ("line", "basis"):
            columns = generator_columns([kind], [t])
            rows = basis(message_words(columns, 3))
            orders.append(coordinate_automorphisms(rows, len(columns)))
        ratio = Fraction(orders[0], orders[1])
        formula = Fraction(2 * factorial(4*t) * factorial(2*t)**3,
                           factorial(3*t)**3 * factorial(t))
        assert ratio == formula
        if t in (4, 5):
            print(f"Repetition {t}: line/basis full symmetry order = {ratio}")


if __name__ == "__main__":
    check_single_block()
    check_multiblock(4)
    check_multiblock(4, weighted=True)
    check_order_growth()
