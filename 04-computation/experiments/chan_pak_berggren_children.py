"""Finite lemmas for the Berggren children and the Hamilton realization."""
from itertools import combinations, permutations, product

from sympy import Matrix, symbols
from sympy.combinatorics import Permutation, PermutationGroup

from chan_pak_consecutive_tripling import paths
from chan_pak_uniform_window import f as cost


STATES = list(product((0, 1), repeat=3))
CORE = (94, 108, 24, 112, 34, 69, 20)
ROWS = ((303, 599), (431, 492), (503, 540), (341, 474),
        (291, 843), (507, 611), (523, 601), (233, 1026))
FORMS = [(h, l, 101) for h, l in ROWS] + [
    (53, 44, 9), (65, 54, 11), (131, 142, 23), (133, 142, 23)]


def moves(s):
    e, a, b = s
    return [(1-e, 1 ^ b, a), (1-e, 1 ^ e ^ b, a), (e, a ^ e, b)]


def reading(s):
    e, a, b = s
    x, y, z = (r*t for _, r, t in moves(s))
    return x, y, z, e, a ^ b


def phi(v):
    x, y, z, e, t = v
    return x ^ y ^ z ^ (e*t)


def tree():
    m = Matrix([[moves(s).count(t) for t in STATES] for s in STATES])
    q = symbols("q")
    assert m.charpoly(q).as_expr() == ((q-3)*(q-1)**3*(q+1)**2*(q*q+3)).expand()
    assert list((m**3)[7, :]) == [5, 2, 5, 2, 2, 3, 4, 4]
    group = PermutationGroup([Permutation([STATES.index(moves(s)[i]) for s in STATES])
                              for i in range(3)])
    assert group.order() == 32 and group.center().order() == 4
    assert group.derived_subgroup().order() == 4
    chords = []
    for s in STATES:
        x, y, z, e, t = reading(s)
        assert phi(reading(s)) == s[1]*s[2]
        chords.append(7-x-2*z-4*y)
    assert chords == [7, 7, 2, 5, 7, 5, 6, 3]
    assert len(set(map(reading, STATES))) == 8


def mark(core, d):
    n = len(core)
    return tuple(r | ((1-(d >> i & 1)) << n) for i, r in enumerate(core)) + (d,)


def gate(v, u=0):
    d = 88
    for i, bit in zip((1, 4, 5, 6, 0), v):
        d ^= bit << i
    bits = bin(u)[2:] if u else ''
    k = len(bits)
    prefix = tuple((1 << (7+k))-(2 << i) for i in range(k))
    mask = sum(int(bit) << i for i, bit in enumerate(bits))
    return mark(prefix+tuple(row << k for row in CORE), (d << k) | mask)


def strong(rows):
    for i in range(len(rows)):
        seen = 1 << i
        for _ in rows:
            for j, r in enumerate(rows):
                if seen >> j & 1:
                    seen |= r
        if seen+1 != 1 << len(rows):
            return False
    return True


def representatives(n):
    # Orbit reduction by all vertex permutations. No external tournament catalog.
    pairs = list(combinations(range(n), 2))
    seen = set()
    for code in range(1 << len(pairs)):
        if code in seen:
            continue
        rows = [0]*n
        for k, (i, j) in enumerate(pairs):
            if code >> k & 1:
                i, j = j, i
            rows[i] |= 1 << j
        for order in permutations(range(n)):
            seen.add(sum(((rows[order[j]] >> order[i]) & 1) << k
                         for k, (i, j) in enumerate(pairs)))
        yield tuple(rows)


def minimality():
    for n, want in ((5, 12), (6, 56)):
        parents = list(representatives(n))
        assert len(parents) == want
        for parent in parents:
            q = [(paths(mark(parent, i)) >> 1) & 1 for i in range(1 << n)]
            for slots in combinations(range(n), 5):
                for base in range(1 << n):
                    if any(base >> i & 1 for i in slots):
                        continue
                    linear = {i: q[base] ^ q[base | 1 << i] for i in slots}
                    edges = [(i, j) for i, j in combinations(slots, 2)
                             if q[base | 1 << i | 1 << j] ^ q[base] ^ linear[i] ^ linear[j]]
                    assert len(edges) != 1 or any(not linear[i] for i in slots if i not in edges[0])


def verify():
    assert paths(CORE) == 101 and strong(CORE)
    pairs = {}
    for v in product((0, 1), repeat=5):
        g = gate(v)
        h = paths(g)
        assert strong(g) and ((h-23)//2) % 2 == phi(v)
        l, r = divmod(paths(gate(v, 2))-h-202, 2)
        assert r == 0 and paths(gate(v, 4)) == h+4*l+101*cost(4)
        pairs[v] = h, l
    assert tuple(pairs[reading(s)] for s in STATES) == ROWS
    vals, slopes = map(set, zip(*pairs.values()))
    assert len(vals) == len(slopes) == 32 and (min(vals), max(vals)) == (233, 581)
    zeroes = [sum((h+l*u+101*t) % 3 == 0 for h, l in pairs.values())
              for u, t in product(range(3), repeat=2)]
    assert min(zeroes) == 8
    for p, pt in zip((3, 5, 7, 11), ((1, 1), (0, 1), (0, 2), (0, 2))):
        good = [(u, t) for u, t in product(range(p), repeat=2)
                if all((h+l*u+c*t) % p for h, l, c in FORMS)]
        assert pt in good
        if p == 3:
            assert good == [(1, 1)]
            assert [(u, t) for u, t in product(range(3), repeat=2)
                    if all((h+l*u+101*t) % 3 for h, l in ROWS)] == [(1, 1)]
        print("p", p, "joint admissible residue pairs", len(good))
    for i, j in combinations(range(12), 2):
        _, a, b = FORMS[i]
        _, c, d = FORMS[j]
        assert (a*d == b*c) == ((i, j) == (10, 11))


if __name__ == '__main__':
    tree()
    minimality()
    verify()
    print("Eight states, five masks, 32 distinct Hamilton counts and minimality verified")
