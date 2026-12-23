"""Two Witt completions of every four-set in Paley(23). Pure Python 3.10+."""
from collections import Counter
from functools import cache
from itertools import combinations

V = frozenset(range(23))
Q = {a*a % 23 for a in range(1, 23)}
A = frozenset((0, 5, 11, 12, 15, 21, 22))


def image(U, u, v):
    return frozenset((u*x+v) % 23 for x in U)


def arc(x, y):
    return (y-x) % 23 in Q


@cache
def end(U, x):
    if len(U) == 1:
        return 1
    return sum(end(U-{x}, y) for y in U if arc(y, x))


def h(U):
    return sum(end(U, y) for y in U)


def bits(U):
    return sum(1 << x for x in U)


def orbit(U):
    return {image(U, u, v) for u in Q for v in V}


def validate_design():
    words = {0}
    for i in V:
        row = bits(image(Q, 1, i))
        words |= {m ^ row for m in words}
    assert len(words) == 4096
    assert min(m.bit_count() for m in words if m) == 7
    family = orbit(A)
    assert len(family) == 253
    assert {m for m in words if m.bit_count() == 7} == set(map(bits, family))
    assert len({frozenset(T) for U in family for T in combinations(U, 4)}) == 8855
    assert all(end(A, x) % 2 and sum(arc(x, t) for t in A) % 2 for x in A)
    reflected = image(A, -1, 0)
    assert all(end(reflected, x) % 2 for x in reflected)
    assert h(A) == 95


def parent_chart():
    extensions = {x: h(A | {x}) for x in V-A}
    assert len(set(extensions.values())) == 16
    assert [len({v % (1 << k) for v in extensions.values()})
            for k in range(1, 8)] == [1, 2, 4, 7, 12, 15, 16]
    print('H(A+x)', extensions)
    counts = Counter()
    for u in Q:
        for c in V:
            S = image(A, -u, c)
            f = c*pow(1+u, -1, 23) % 23
            if len(A & S) >= 4:
                counts[len(A & S), f in A] += 1
                ties = {x for x in V-A-S if h(S | {x}) == extensions[x]}
                assert ties == {f}-A
    assert counts == {(4, False): 12, (4, True): 8, (5, True): 3}
    print('Opposite overlap and interior fixed point', counts)
    S = image(A, -3, -1)
    T = S & A
    assert T == {0, 5, 12, 22} and h(T) == 3
    for U in (A, S):
        assert sorted(h(T | {y}) for y in U-T) == [5, 5, 13]
        assert h(U | {17}) == 275
    assert (h(A-T), h(S-T)) == (3, 1)
    assert (end(A | {17}, 17), end(S | {17}, 17)) == (44, 27)


def census():
    # All sets in a square-affine orbit have the same exterior weight.
    todo = set(map(frozenset, combinations(V, 7)))
    weights = Counter()
    counts95 = Counter()
    while todo:
        U = todo.pop()
        O = orbit(U)
        assert len(O) == 253
        todo -= O
        W = [y for y in U if end(U, y) % 2]
        t = sum(sum(arc(y, x) for y in W) % 2 for x in V-U)
        weights[t] += 1
        if h(U) == 95:
            counts95[t] += 1
        end.cache_clear()
    assert sum(weights.values()) == 969
    assert weights[0] == weights[16] == 1
    assert min(t for t in weights if t) == 3
    assert max(t for t in weights if t != 16) == 13
    assert counts95 == {0: 1, 7: 2, 8: 3, 9: 4, 12: 1, 16: 1}
    print('Exterior endpoint parity weights', sorted(weights.items()))
    print('Restricted to H=95', sorted(counts95.items()))


if __name__ == '__main__':
    validate_design()
    parent_chart()
    census()
