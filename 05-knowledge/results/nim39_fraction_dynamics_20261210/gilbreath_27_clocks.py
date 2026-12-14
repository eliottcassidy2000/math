"""Replay GILBREATH-27-CLOCKS.md with python3 -B gilbreath_27_clocks.py."""
from collections import defaultdict
from itertools import combinations, product
from math import prod

from gilbreath_chanpak_100 import add, explore, pair

P = (3, 5, 7, 13, 19, 37, 73)
ORD = (2, 4, 3, 12, 18, 36, 9)
K = 78557


def transpose(c):
    labels = (0, 3, 2, 1, 4, 5, 6, 7)
    return tuple(sum((c[i] >> j & 1) << k for k, j in enumerate(labels))
                 for i in labels)


def detector(k, e):
    return frozenset(p for p in P if (1 + k * pow(2, e, p)) % p == 0)


def six_states():
    root = add((4, 1, 34, 7, 15, 91, 31), 21)
    graph, _ = explore(root, 0)
    labels = {}
    for c in graph:
        h, h1 = pair(c)
        assert h1 == h + 100
        x, b = (h - 27) // 6, (c[1] >> 3) & 1
        assert h == 27 + 6 * x
        labels[c] = (x, b)
    assert set(labels.values()) == set(product(range(3), range(2)))
    for c, (x, b) in labels.items():
        assert labels[transpose(c)] == (x, 1 - b)
        nbrs = {(1, b)} if x != 1 else {(0, b), (2, b), (1, 1 - b)}
        assert {labels[y] for y in graph[c]} == nbrs
        assert len(graph[c]) == len(nbrs)
    return sorted(labels.values(), key=lambda z: z[::-1])


def expected(x, b):
    return frozenset(p for p, test in [(5, (x + b) % 2), (19, x == 1),
                                        (73, x == 2), (37, x == b == 0)] if test)


def exit_collatz(e):
    n, vals = K * 2**e + 1, []
    while True:
        n = 3 * n + 1
        v = (n & -n).bit_length() - 1
        vals.append(v)
        n //= 2**v
        if v != 2:
            break
    assert vals == [2] * ((e - 1) // 2) + [1]
    assert n == 2 + K * 3**((e + 1) // 2)
    return n


def clocks(states):
    for x, b in states:
        e = 27 + 6 * x + 18 * b
        mark = detector(K, e)
        assert mark == expected(x, b)
        print("x,b", (x, b), "e mod 36", e % 36, "detectors", sorted(mark),
              "M,Y mod 19", (1 + K * 2**e) % 19, exit_collatz(e) % 19)
    sufficient = []
    for size in range(len(P) + 1):
        for q in combinations(P, size):
            if len({expected(*s).intersection(q) for s in states}) == 6:
                sufficient.append(set(q))
    assert all(r >= {5, 19, 73} for r in sufficient) and {5, 19, 73} in sufficient
    for j in range(72):
        e = 3 + 6 * j
        y = exit_collatz(e)
        assert exit_collatz(e + 6) - 2 == 27 * (y - 2)
        assert (y - 2) % 19 == (9 * K * pow(8, j, 19)) % 19
        assert (15 * (y - 2)**2 - K * pow(2, e, 19)) % 19 == 0


def palette(states):
    """Use the inherited radix-trie parametrization. Recover the two row orders."""
    model = defaultdict(list)
    modulus = prod(P)
    for t, step, side in product(range(36), (6, -6), (1, -1)):
        e13 = next(e for e in range(12) if (e - t) % 4 == 0 and (e - t + side) % 3 == 0)
        phases = (t + 1, t + 2, t + side, e13, t + step, t, t + 2 * step)
        k = sum((modulus // p) * pow(modulus // p, -1, p) * (-pow(2, -e, p))
                for p, e in zip(P, phases)) % modulus
        if k % 2 == 0:
            k += modulus
        sig = {}
        for x, b in states:
            e = (t + step * x + 18 * b) % 36
            sig[e] = detector(k, e)
            assert sig[e] == expected(x, b)
        assert detector(k, t + 4) == {7 if side == 1 else 13}
        model[tuple(sorted(sig.items()))].append((k, side))
    assert len(model) == 72 and all(len(v) == 2 for v in model.values())
    chosen = tuple(sorted(((27 + 6 * x + 18 * b) % 36, expected(x, b)) for x, b in states))
    assert sorted(model[chosen]) == [(78557, 1), (92452757, -1)]
    print("six-address fibers", len(model), "each size 2. Selected", model[chosen])


def lifts():
    assert 27**2 - 27 + 1 == 19 * 37 == 703
    for j in range(6):
        b = pow(27, j, 703)
        assert pow(64, j, 703) == (38 * b - 37 * b * b) % 703
    for c in range(1, 8):
        order = 6 * 37**(c - 1)
        m = 37**c
        for base in (64, 27):
            assert pow(base, order, m) == 1
            assert all(pow(base, order // p, m) != 1 for p in (2, 3, 37) if order % p == 0)
        for j in (0, 1, 2, 6, 37, 37**(c - 1), order + 1):
            assert (pow(64, j, m) == pow(27, j, m)) == (j % (37**(c - 1)) == 0)
    u = 1
    for a in range(1, 8):
        m = 19**a
        order = 6 * 19**(a - 1)
        if a > 1:
            u = next(i for i in range(u, order, order // 19) if pow(8, i, m) == 27 % m)
        for base in (8, 27):
            assert pow(base, order, m) == 1
            assert all(pow(base, order // p, m) != 1 for p in (2, 3, 19) if order % p == 0)
        for j in (0, 1, 2, 7, 18, 19, 361, order // 2, order + 1):
            assert pow(27, 2 * j, m) == pow(64, u * j, m)
            assert (pow(27, 2 * j, m) == pow(64, j, m)) == (j % (19**(a - 1)) == 0)
        print("19-adic exponent", a, u)


def poly_product(x, y):
    return 0 if not y else ((x if y & 1 else 0) ^ poly_product(x << 1, y >> 1))


def column_orbit(f):
    r = 1
    for period in range(1, 37):
        r <<= 1
        if r.bit_length() == f.bit_length():
            r ^= f
        if r == 1:
            return period
    raise AssertionError("not a divisor")


def check_cost():
    solutions = []
    for idx in product(range(5), repeat=3):
        f = 1
        for count, g in zip(idx, (3, 7, 73)):  # Phi_1, Phi_3, Phi_9 over F2
            for _ in range(count):
                f = poly_product(f, g)
        if f != 1 and column_orbit(f) == 36:
            solutions.append((f.bit_length() - 1, idx))
    assert min(solutions) == (9, (3, 0, 1))
    assert sum(d == 9 for d, _ in solutions) == 1
    print("minimum clock-equivariant label dimension", min(solutions))


if __name__ == "__main__":
    states = six_states()
    clocks(states)
    palette(states)
    lifts()
    check_cost()
