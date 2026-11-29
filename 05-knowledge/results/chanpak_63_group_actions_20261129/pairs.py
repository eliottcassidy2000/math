"""The 11/13 doubling tower, its 23/25 square, and the complete rooted target test."""
from collections import Counter, defaultdict
from functools import cache
from itertools import permutations, product
from math import comb, gcd
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] /
                       "torsion_24_prime_graphs_20261129"))
from nine_gates import append_vertex, height, neutral_flips, registers, schema, tournament


def flip(rows, edge):
    i, j = edge
    result = list(rows)
    result[i] ^= 1 << j
    result[j] ^= 1 << i
    return tuple(result)


def relabel(rows, p):
    return tuple(sum(((rows[i] >> j) & 1) << k for k, j in enumerate(p)) for i in p)


def physical_square():
    a = tuple(tournament(3, 5, schema(5)[0]))
    b = flip(a, (0, 2))
    assert (a, b) == ((14, 12, 24, 16, 3), (10, 12, 25, 16, 3))
    other = tuple(tournament(10, 5, schema(5)[0]))
    extensions = []
    for edge, target in neutral_flips(a, other):
        for mask in range(32):
            states = [registers(append_vertex(t, mask)) for t in (a, target)]
            if sorted([v[0][0] for v in states]) == [23, 25]:
                extensions.append((edge, mask))
    assert extensions == [((0, 2), 16), ((0, 2), 24), ((1, 3), 14), ((1, 3), 15)]
    top = append_vertex(b, b[3])
    left, right = flip(top, (3, 4)), flip(top, (0, 2))
    bottom = flip(left, (0, 2))
    assert [registers(t)[0] for t in (top, left, right, bottom)] == [
        (25, 2, 50, 9), (23, 2, 50, 9), (23, 1, 75, 9), (19, 1, 73, 9)]
    old = [append_vertex(tuple(tournament(i, 5, schema(5)[0])), 13) for i in (1, 5)]
    identifications = [p for p in permutations(range(6)) if [relabel(t, p) for t in (top, left)] == old]
    assert len(identifications) == 1
    print("Inherited flat edge relabeling:", identifications[0])
    assert sorted(v[-1] for v in registers(left)) != sorted(v[-1] for v in registers(right))
    print("Deletion multisets of the two 23s:",
          *[sorted(v[-1] for v in registers(t)) for t in (left, right)])
    print("Five to six site extension masks:", extensions)
    return [top, left, right, bottom]


@cache
def colored(m, runs):
    """Nonempty allocations of m ordered vertices among distinguishable runs."""
    return sum((-1)**j * comb(runs, j) * (runs - j)**m for j in range(runs + 1))


@cache
def extreme(m, runs, avoid):
    """One specific vertex fixed in a run; 'avoid' earlier or later vertices cannot join it."""
    if runs <= 0:
        return 0
    return sum((-1)**j * comb(runs - 1, j) * (runs - j - 1)**avoid *
               (runs - j)**(m - 1 - avoid) for j in range(runs))


@cache
def decorated(order):
    """Every insertion of the distinguished block in separated gaps of a quotient path."""
    words = []
    for gap_mask in range(1 << (len(order) + 1)):
        word = []
        for i in range(len(order) + 1):
            if (gap_mask >> i) & 1:
                word.append(5)
            if i < len(order):
                word.append(order[i])
        words.append(tuple(word))
    return tuple(words)


class Counts:
    def __init__(self, rows):
        self.tables = defaultdict(Counter)

        @cache
        def legal(order):
            return [w for w in decorated(order)
                    if all(rows[i] & (1 << j) for i, j in zip(w, w[1:]))]

        for omitted in range(6):
            singles = tuple(v for v in range(5) if v != omitted)
            for order in permutations(singles):
                for w in legal(order):
                    runs = w.count(5)
                    if omitted == 5:
                        self.tables['h'][runs] += 1
                        self.tables['e', w[-1]][runs] += 1
                    else:
                        self.tables['g', omitted][runs] += 1
                if omitted == 5:
                    for i in range(len(order) + 1):
                        for u, v in product(legal(order[:i]), legal(order[i:])):
                            if v:
                                self.tables['u', v[0]][u.count(5) + v.count(5)] += 1
        assert max(self.tables['h']) <= 2
        assert all(max(self.tables['u', r], default=0) <= 3 for r in range(6))

    def read(self, m, root):
        def evaluate(key, size):
            return sum(c * colored(size, t) for t, c in self.tables[key].items())
        h = evaluate('h', m)
        if root < 5:
            return h, evaluate(('e', root), m), evaluate(('u', root), m), evaluate(('g', root), m)
        j = root - 5
        assert 0 <= j < m
        end = sum(c * extreme(m, t, m - 1 - j) for t, c in self.tables['e', 5].items())
        split = sum(c * extreme(m, t, j) for t, c in self.tables['u', 5].items())
        return h, end, split, evaluate('h', m - 1)


def invert(first, second, target):
    """Yield exact deterministic inverse verdicts, or the surviving one-equation states."""
    h, e, u, g = first
    k, f, t, z = second
    determinant = z * u - g * t
    for parity, sign in product(range(2), (-1, 1)):
        rhs = z * (target - sign - h + parity * e) - g * (target + sign - k + parity * f)
        if determinant:
            x, rem = divmod(rhs, determinant)
            if not rem and x >= 0 and x % 2 == parity:
                if (height(first, x), height(second, x)) == (target - sign, target + sign):
                    yield 'hit', x
                else:
                    yield 'tested', None
            else:
                yield 'division', None
        elif rhs:
            yield 'inconsistent', None
        else:
            # Read the low parity bit before considering arbitrary remaining bits.
            reduced = (h + parity * (u - e), parity * g, 2 * u - parity * g, g)
            modulus = gcd(reduced[2], g)
            if (target - sign - reduced[0]) % modulus:
                yield 'modular', None
            else:
                yield 'remaining', (sign, reduced)


def single_block_words(rows, block):
    """Count quotient Hamilton words by number of maximal runs of a repeatable block."""
    full = ((1 << len(rows)) - 1) ^ (1 << block)

    @cache
    def walk(used, last):
        counts = Counter({0: 1}) if used == full else Counter()
        candidates = (full | (1 << block)) if last < 0 else rows[last]
        for j in range(len(rows)):
            if not (candidates & (1 << j)) or (used & (1 << j)):
                continue
            if j == block:
                for r, c in walk(used, j).items():
                    counts[r + 1] += c
            else:
                counts.update(walk(used | (1 << j), j))
        return counts

    return walk(0, -1)


def fermat_contact(square):
    # Vertex 6 joins the chain after its predecessor 5. The two later vertices
    # beat only 6. Replacing vertex 5 by t >= 0 clones leaves 6 distinguished.
    expected = [(73, 133, 60), (77, 155, 75), (63, 123, 60), (61, 127, 65)]
    for q, coeff in zip(square, expected):
        rows = append_vertex(q, q[-1])
        rows = append_vertex(append_vertex(rows, 1 << 6), 1 << 6)
        assert single_block_words(rows, 5) == dict(enumerate(coeff))
        two_contacts = append_vertex(append_vertex(q, 1 << 5), 1 << 5)
        assert registers(two_contacts)[0][0] == coeff[0]
    print("Coefficients on the 61/63 construction (empty, one, two runs):", expected)


def target_test(square):
    tables = [Counts(rows) for rows in square]
    for rows, counts in zip(square, tables):
        for m in range(1, 4):
            assert tuple(counts.read(m, r) for r in range(len(rows))) == registers(rows)
            rows = append_vertex(rows, rows[-1])
    edges = [(0, 1), (0, 2), (1, 3), (2, 3)]
    target = 2**60 * (2**61 - 1)
    totals = Counter()
    remaining = defaultdict(list)
    m = 1
    while min(table.read(m, 0)[0] for table in tables) <= target + 1:
        for root in range(m + 5):
            states = [table.read(m, root) for table in tables]
            for i, j in edges:
                for category, data in invert(states[i], states[j], target):
                    totals[category] += 1
                    if category == 'hit':
                        print('WITNESS', m, root, (i, j), data)
                    if category == 'remaining':
                        remaining[data].append((m, root, i, j))
        m += 1
    print("Admissible transitive lengths through", m - 1, "inverse counts", dict(totals))
    assert totals == dict(remaining=2, inconsistent=6, tested=718, division=119082)
    assert all((m, r, i, j) == (1, 0, 0, 1) for cases in remaining.values()
               for m, r, i, j in cases)
    for key, instances in remaining.items():
        print("Scalar remainder", key, "from", instances)


if __name__ == '__main__':
    square = physical_square()
    fermat_contact(square)
    target_test(square)
