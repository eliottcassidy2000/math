"""Petersen filtered-count certificate and all-board two-deletion connectivity test."""
from collections import Counter
from itertools import combinations, permutations
from math import comb


def petersen_boards():
    pairs = list(combinations(range(5), 2))
    vertices = range(10)
    edges = [(a, b) for a, b in combinations(vertices, 2)
             if not set(pairs[a]).intersection(pairs[b])]
    bit = {p: 1 << j for j, p in enumerate(combinations(vertices, 2))}
    # Petersen is vertex-transitive via permutations of the five ground labels.
    bits = [[bit.get((i, j), bit.get((j, i), 0)) for j in vertices] for i in vertices]
    boards = set()
    for tail in permutations(range(1, 10)):
        perm = (0,) + tail
        boards.add(sum(bits[perm[a]][perm[b]] for a, b in edges))
    return boards


def squeeze(n, mask):
    rows = [(1 << (n + 1)) - (1 << (i + 1)) for i in range(n + 1)]
    for idx, (i, j) in enumerate(combinations(range(n), 2)):
        if mask >> idx & 1:
            rows[i] ^= 1 << (j + 1)
            rows[j + 1] ^= 1 << i
    return rows


def iter_paths(rows):
    total = (1 << len(rows)) - 1
    def walk(prefix, available):
        if not available:
            yield prefix
            return
        choices = available & (rows[prefix[-1]] if prefix else total)
        while choices:
            bit = choices & -choices
            choices -= bit
            yield from walk(prefix + (bit.bit_length() - 1,), available ^ bit)
    return walk((), total)


def decode(rows, path):
    n = len(path) - 1
    return sum(((rows[path[j+1]] >> path[i]) & 1) << bit
               for bit, (i, j) in enumerate(combinations(range(n), 2)))


def reachable(rows, start_bit, remaining):
    reached = front = start_bit
    while front:
        bit = front & -front
        front -= bit
        new = rows[bit.bit_length() - 1] & remaining & ~reached
        reached |= new
        front |= new
    return reached == remaining


def deletion_census(boards):
    n = 11
    all_sites = (1 << n) - 1
    surviving_sets = [all_sites ^ (1 << i) ^ (1 << j)
                      for i, j in combinations(range(n), 2)]
    masks = [sum(1 << i for i in group) for group in combinations(range(n), 3)]
    cuts = 0
    for board in boards:
        rows = squeeze(10, board)
        back = [all_sites ^ row ^ (1 << i) for i, row in enumerate(rows)]
        assert min(r.bit_count() for r in rows) == min(r.bit_count() for r in back) == 3
        for remaining in surviving_sets:
            first = remaining & -remaining
            assert reachable(rows, first, remaining)
            assert reachable(back, first, remaining)
        neighborhoods = {m for m in rows + back if m.bit_count() == 3}
        for erased in masks:
            remaining = all_sites ^ erased
            first = remaining & -remaining
            strong = reachable(rows, first, remaining) and reachable(back, first, remaining)
            assert strong == (erased not in neighborhoods)
            cuts += not strong
    assert cuts == 113988
    return len(boards) * comb(n, 2), len(boards) * comb(n, 3), cuts


def main():
    boards = petersen_boards()
    assert len(boards) == 30240
    seed = [1958, 884, 1784, 1395, 1569, 960, 1937, 1306, 532, 1160, 290]
    assert decode(seed, tuple(range(11))) in boards
    collision = [1468, 1457, 1898, 1010, 1412, 1680, 1587, 1860, 608, 19, 776]
    expected_scores = [7, 6, 7, 7, 4, 4, 6, 5, 3, 3, 3]
    for rows, expected_marked in ((seed, 7), (collision, 0)):
        assert [r.bit_count() for r in rows] == expected_scores
        total = marked = cyclic_triples = cuts = 0
        for path in iter_paths(rows):
            total += 1
            marked += decode(rows, path) in boards
        assert (total, marked) == (43283, expected_marked)
        all_sites = (1 << 11) - 1
        back = [all_sites ^ r ^ (1 << i) for i, r in enumerate(rows)]
        for u, v in combinations(range(11), 2):
            surviving = all_sites ^ (1 << u) ^ (1 << v)
            first = surviving & -surviving
            assert reachable(rows, first, surviving) and reachable(back, first, surviving)
        for u, v, w in combinations(range(11), 3):
            cyclic_triples += (rows[u] >> v & 1) == (rows[v] >> w & 1) == (rows[w] >> u & 1)
            erased = (1 << u) | (1 << v) | (1 << w)
            surviving = all_sites ^ erased
            first = surviving & -surviving
            cut = not (reachable(rows, first, surviving) and reachable(back, first, surviving))
            assert cut == (erased in rows or erased in back)
            cuts += cut
        assert (cyclic_triples, cuts) == (41, 6)
        print('11-site paths, Petersen-compatible, cyclic triples, minimum cuts:',
              total, marked, cyclic_triples, cuts)
    gate = [6, 12, 8, 1]
    types = Counter(decode(gate, path).bit_count() for path in iter_paths(gate))
    assert types == {1: 1, 2: 3, 3: 1}
    print('15-site paths and two marked counts:', 5*total, 7, 21)
    print('Petersen two-deletion checks, three-deletion checks, three-site cuts:', deletion_census(boards))
    print('First seven (odd leg, even leg, hypotenuse, degree):')
    for t in range(3, 16, 2):
        b = (t*t-1)//2
        d = (t*t+3)//4
        print(t,b,b+1,d)


if __name__ == '__main__':
    main()
