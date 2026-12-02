"""Strong marked squares, their reentry profiles, and the Paley seven-path decoder."""

from collections import Counter
from functools import cache
from itertools import combinations, permutations, product


LOW = (2, 4, 33, 7, 15, 91, 31)
HIGH = (2, 12, 41, 81, 39, 75, 151, 63)


def flip(rows, pair):
    u, v = pair
    changed = list(rows)
    changed[u] ^= 1 << v
    changed[v] ^= 1 << u
    return tuple(changed)


def square(rows, first, second):
    return (rows, flip(rows, first), flip(rows, second),
            flip(flip(rows, first), second))


@cache
def height(rows):
    n = len(rows)
    starts = [[0] * n for _ in range(1 << n)]
    for mask in range(1, 1 << n):
        for i, row in enumerate(rows):
            if not mask & (1 << i):
                continue
            ends = mask & row
            count = int(mask == (1 << i))
            previous = starts[mask ^ (1 << i)]
            while ends:
                bit = ends & -ends
                count += previous[bit.bit_length()-1]
                ends ^= bit
            starts[mask][i] = count
    return sum(starts[-1])


def is_strong(rows):
    full = (1 << len(rows))-1
    for start in range(len(rows)):
        seen = 1 << start
        while True:
            old = seen
            for i, out in enumerate(rows):
                if seen & (1 << i):
                    seen |= out
            if seen == old:
                break
        if seen != full:
            return False
    return True


def extend(rows, outgoing):
    n = len(rows)
    return tuple(row if outgoing & (1 << i) else row | (1 << n)
                 for i, row in enumerate(rows)) + (outgoing,)


def signatures(rows):
    colors = Counter()
    for word in permutations(range(len(rows[0]))):
        signature = sum(1 << i for i, row in enumerate(rows)
                        if all(row[a] & (1 << b) for a, b in zip(word, word[1:])))
        if signature:
            colors[signature] += 1
    return colors


def automorphism_order(rows):
    degrees = [v.bit_count() for v in rows]
    count = 0
    for perm in permutations(range(len(rows))):
        if any(degrees[i] != degrees[j] for i, j in enumerate(perm)):
            continue
        if all((rows[i] >> j) % 2 == (rows[perm[i]] >> perm[j]) % 2
               for i, j in combinations(range(len(rows)), 2)):
            count += 1
    return count


def square_checks():
    low = square(LOW, (2, 4), (0, 3))
    high = square(HIGH, (0, 2), (1, 5))
    base = (27, 31, 33, 37)
    extension_sets = []
    for boards, factor, mark, reentry, common in [
        (low, 1, 6, (12, 11, 14, 13), 14),
        (high, 7, 7, (86, 97, 108, 119), 137),
    ]:
        counts = tuple(map(height, boards))
        assert counts == tuple(factor*h for h in base)
        assert all(map(is_strong, boards))
        assert all(automorphism_order(rows) == 1 for rows in boards)
        colors = signatures(boards)
        assert colors[15] == common
        for i in range(4):
            assert sum(v for k, v in colors.items() if k & (1 << i)) == counts[i]
        for i, rows in enumerate(boards):
            assert len(rows)-1-rows[mark].bit_count() == 1
            # Add a twin with the same outside arcs, beaten by the marked vertex.
            twins = extend(rows, rows[mark])
            assert height(twins) == height(rows) + 2*reentry[i]
        extensions = set()
        for contacts in range(1, (1 << len(boards[0]))-1):
            extensions.add(tuple(height(extend(rows, contacts)) for rows in boards))
        extension_sets.append(extensions)
        print(f"height square {counts}, two-run words {reentry}, common paths {common}")
    low_cuts, high_cuts = extension_sets
    assert not any(tuple(7*h for h in row) in high_cuts for row in low_cuts)
    print("no jointly septupling strong one-vertex cut among 126 x 254 choices")


def normalized_paths():
    paths = []
    for word in product(range(3), repeat=6):
        sites = [0]
        for digit in word:
            sites.append((sites[-1] + 2**digit) % 7)
        if len(set(sites)) == 7:
            paths.append(word)
    return paths


def paley_checks():
    words = normalized_paths()
    assert len(words) == 27
    address = lambda w: (w[1], w[3], w[5] if w[1] == w[3] else w[0])
    assert {address(w) for w in words} == set(product(range(3), repeat=3))
    fixed = Counter(len({tuple(w[i] for i in idx) for w in words})
                    for idx in combinations(range(6), 3))
    assert fixed == {18: 4, 21: 10, 24: 6}
    assert len({w[:4] for w in words}) == 27
    for w in words:
        shifted = tuple((x+1) % 3 for x in w)
        assert address(shifted) == tuple((x+1) % 3 for x in address(w))
    plus = {frozenset((u, (u+1) % 7, (u+3) % 7)) for u in range(7)}
    minus = {frozenset((-x) % 7 for x in line) for line in plus}
    for plane in (plus, minus):
        assert all(sum(set(pair) <= line for line in plane) == 1
                   for pair in combinations(range(7), 2))
    for a, b in product(range(3), repeat=2):
        triple = frozenset((0, 2**a, (2**a+2**b) % 7))
        assert (triple in plus) == ((b-a) % 3 == 1)
        assert (triple in minus) == ((b-a) % 3 == 2)
    print(f"27 translation classes, fixed triple projection sizes {dict(sorted(fixed.items()))}")


if __name__ == "__main__":
    assert height((2, 24, 35, 21, 69, 27, 47)) == 77
    square_checks()
    paley_checks()
