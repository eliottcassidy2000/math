"""Integer witnesses for the disjoint trade bounds on the fixed seed."""

from itertools import combinations, product
from check_six import seven, banks, U, rows

# Each maximal matching in lexicographic order, class t, absolute and signed weights.
prices = [
    (10, (18, 6, 0, 18, 6, 0, 12, 0, 12), (3, -1, 2, 1, -1, -5, 5, 3, 2)),
    (0, (0, 6, 0, 6, 6, 0, 0, 0, 6), (2, -1, 0, -2, 1, -2, -2, 0, 2)),
    (0, (0, 0, 0, 7, 7, 0, 0, 0, 0), (-2, 0, 0, -3, -1, 0, 2, 0, 0)),
    (10, (16, 5, 16, 0, 5, 0, 10, 0, 11), (1, 1, -5, 0, -1, 1, 6, -3, -3)),
    (0, (0, 0, 0, 7, 0, 0, 0, 0, 0), (-4, 0, 0, 1, 0, 2, 0, 2, 0)),
    (0, (3, 0, 0, 0, 0, 0, 0, 0, 0), (0, 0, 0, -1, 0, -2, 0, 0, 0)),
    (10, (14, 0, 14, 5, 0, 5, 9, 5, 9), (2, -1, -1, -2, -3, 2, 6, 1, -3)),
    (0, (7, 0, 0, 0, 7, 0, 0, 0, 0), (-1, 0, 2, 0, -3, -2, 0, 0, 0)),
]
Q = [U(z) for z in rows]
assert len(seven) == 12 and len(banks) == len(prices) == 8
assert all(sum(v) % 7 == 0 for v in zip(*Q))
for n in range(len(seven) + 1):
    for sub in combinations(seven, n):
        if len(set(sum(sub, ()))) == 2 * n:
            assert any(set(sub) <= set(m) for m in banks)
for index, (pairs, (t, a, d)) in enumerate(zip(banks, prices)):
    assert t not in sum(pairs, ()) and min(a) >= 0
    V = [[(x - y) % 7 for x, y in zip(Q[i], Q[j])] for i, j in pairs]
    costs = []
    targets = set()
    for word in product((-1, 0, 1), repeat=9):
        w = tuple(sum(x * y for x, y in zip(word, c)) % 7 for c in zip(*V))
        targets.add(w)
        if w == Q[t]:
            costs.append(sum(abs(x) * y + x * z for x, y, z in zip(word, a, d)))
    assert len(targets) == 343
    need = 56 * min(costs)
    have = 28 * sum(a)
    assert need > have
    print(
        "bank",
        index,
        "class",
        t,
        "possible words",
        len(costs),
        "required",
        need,
        "available if each size <= 14",
        have,
    )

# Additional price certificates with a separate bound for each switch size.
from ast import literal_eval
from pathlib import Path

details = Path(__file__).with_name("prices.txt").read_text().splitlines()
assert len(details) == 8
for index, (pairs, line) in enumerate(zip(banks, details)):
    V = [[(x - y) % 7 for x, y in zip(Q[i], Q[j])] for i, j in pairs]
    pool = {}
    for z in product((-1, 0, 1), repeat=9):
        v = tuple(sum(x * y for x, y in zip(z, c)) % 7 for c in zip(*V))
        pool.setdefault(v, []).append(z)
    min_sizes = [0] * 9
    for k, t, a, *v in literal_eval(line):
        d, need = v[:-1], v[-1]
        i, j = pairs[k]
        own = t in (i, j)
        assert len(d) == 9 and a > 0 and need > 0
        assert not own or d[k] == 0
        assert own or t not in sum(pairs, ())
        words = [
            z for z in pool[Q[t]] if not (t == i and z[k] < 0 or t == j and z[k] > 0)
        ]
        assert (
            words
            and min(a * abs(z[k]) - sum(x * y for x, y in zip(d, z)) for z in words)
            >= need
        )
        denom = a * (1 if own else 2)
        min_sizes[k] = (8 * need + denom - 1) // denom
    print("bank", index, "lower bounds in cosets of seven", min_sizes)
    assert (max(min_sizes) <= 4) == (index in (0, 3, 6))
