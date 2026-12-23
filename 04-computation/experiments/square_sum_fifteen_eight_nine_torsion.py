"""Verify the 15-vertex graph, five-name Walsh generators and quarter turn."""
from itertools import combinations, product
from math import isqrt, prod

import tournament_lyndon_even_graph_primitives as ly


def check(ok):
    if not ok:
        raise ArithmeticError("verification failed")


def graph_check():
    v = range(1, 16)
    es = {e for e in combinations(v, 2) if isqrt(sum(e))**2 == sum(e)}
    path = [8, 1, 15, 10, 6, 3, 13, 12, 4, 5, 11, 14, 2, 7, 9]
    check(es == {tuple(sorted(e)) for e in zip(path, path[1:])} | {(1, 3)})
    reduced = [[sum(i in e for e in es) if i == j else -int(tuple(sorted((i, j))) in es)
                for i in v if i != 8] for j in v if j != 8]
    check(ly.determinant(reduced) == 5)
    slots = [{i, 16-i} for i in path[::2]]
    check(set.union(*slots) == set(v) and sum(map(len, slots)) == 15)
    charges = dict(zip([1, 3, 6, 10, 15], range(5)))
    charges[8] = 0
    charges.update({i: 1 for i in path[6:]})
    for i in v:
        check(sum(charges[i]-charges[j] for j in v
                  if tuple(sorted((i, j))) in es) % 5 == 0)
    groups = [{charges[i] for i in s} for s in slots]
    check(groups == [{0}, {0, 4}, {2, 3}] + [{1}]*5)
    check([i for i, s in enumerate(slots) if s & set(path[1:6])] == [1, 2, 3])
    print("slots", slots, "charge sets", groups)


def matrix():
    for n in range(1, 6):
        ly.CAN[n], graphs = ly.catalog(n)
    ts = sorted(set(ly.CAN[5].values()))
    words = sorted(ly.word(t) for t in ts if ly.lyndon(ly.word(t)))
    gs = sorted(g for g in graphs if len(ly.components(5, lambda i, j: g & ly.bit(5, i, j))) == 1)
    gs.insert(0, gs.pop(gs.index(58)))
    check(gs == [58, 15, 29, 62, 63, 126, 221, 495])
    check(words == [((1, 0), (1, 0), (3, 2)), ((1, 0), (4, 4))] +
          [((5, m),) for m in (8, 10, 12, 40, 41, 76)])
    W = {(t, g): sum(sign*(-1)**((z & ~t[1]).bit_count()) for z, sign in graphs[g].items())
         for t in ts for g in gs}
    C = [[sum(a*W[t, g] for t, a in ly.primitive(w).items()) for g in gs] for w in words]
    check(all(x % 16 == 0 for r in C for x in r))
    return words, [[x//16 for x in r] for r in C]


P = [[1, 0, 0, 1, 0, 1, 0, 0],
     [3, 1, 0, 0, 0, 0, 0, 0],
     [5, 0, 1, 1, 1, 3, 1, 5],
     [3, 0, 0, 0, 1, 3, 1, 2],
     [0, 0, 0, 0, 0, 0, 1, 1]]
moduli = (2, 4, 8, 4, 2)


def check_lattice(C):
    U = P + [[int(i == j) for i in range(8)] for j in (0, 5, 7)]
    check(ly.determinant(U) == 1)
    V = []
    for row, m in zip(U, moduli + (1, 1, 1)):
        vals = [sum(x*y for x, y in zip(row, c)) for c in zip(*C)]
        check(all(v % m == 0 for v in vals))
        V.append([v//m for v in vals])
    check(ly.determinant(V) == 1)
    check(ly.determinant(C) == prod(moduli))
    for i, (a, b) in enumerate(((3, 2), (1, None), (2, None), (4, 2), (6, 4))):
        for j, row in enumerate(P):
            check((row[a] - (0 if b is None else row[b])) % moduli[j] == int(i == j))
    print("unimodular certificate", ly.determinant(U), ly.determinant(V), "det", ly.determinant(C))


def radius(words):
    for i, w in enumerate(words[2:], 2):
        choices = {i}
        for a, b in ly.pairs(5):
            t = ly.CAN[5][w[0][1] ^ ly.bit(5, a, b)]
            if ly.word(t) in words:
                choices.add(words.index(ly.word(t)))
        group = {(0,)*5}
        for j in sorted(choices):
            group = {tuple((x+t*r[j]) % m for x, r, m in zip(g, P, moduli))
                     for g in group for t in range(8)}
        check(len(group) == [256, 512, 512, 64, 512, 64][i-2])
        check(ly.stats(w[0])[1] % 2 == 1-P[-1][i])
        print("strong", w, "paths/cycles", ly.stats(w[0]), "neighbors", sorted(choices), "size", len(group))
    base = 1023 ^ ly.bit(5, 0, 4)
    for flips, idx in [((), 2), (((0, 1),), 1), (((0, 2),), 3), (((0, 3),), 4),
                       (((0, 3), (2, 4)), 6)]:
        mask = base
        for i, j in flips:
            mask ^= ly.bit(5, i, j)
        check(ly.word(ly.CAN[5][mask]) == words[idx])


def converse(C):
    # G = I + column * (e0-e1)^T in the original row coordinates.
    vector = (0, 2, 3, 2, 4, 3, 3, 3)
    masks = [58, 15, 29, 62, 63, 126, 221, 495]
    for j, g in enumerate(masks):
        for i in range(8):
            check(C[i][j]+vector[i]*(C[0][j]-C[1][j]) == (-1)**g.bit_count()*C[i][j])
    v = (1, 2, 4, 2, 0)
    check(tuple(sum(a*b for a, b in zip(r, vector)) % d for r, d in zip(P, moduli)) == v)
    check([a % 2 for a in P[1]] == [1, 1, 0, 0, 0, 0, 0, 0])

    def turn(z):
        return tuple((a+z[1]*(i == 4)+z[4]*v[i]) % d
                     for i, (a, d) in enumerate(zip(z, moduli)))

    for z in product(*map(range, moduli)):
        check(turn(turn(z)) == tuple((a+z[1]*b) % d for a, b, d in zip(z, v, moduli)))
        check((turn(z)[0] == z[0]) == (z[4] == 0))
    print("torsion quarter-turn identities", prod(moduli))


def linear_test():
    W = [w for w in product((0, 1), repeat=5) if sum(w) % 2 == 0]
    check(len(W) == 16)
    marks = set()
    for w in W:
        a, b = w[0], w[1] ^ w[4]
        c = w[2] ^ w[4]
        marks.add((a, b, c))
        rotated = [w[(j*3) % 5] for j in range(5)]
        check((rotated[0], rotated[1] ^ rotated[4]) == (a, a ^ b))
        check(rotated[2] ^ rotated[4] == c ^ b)
    check(len(marks) == 8)
    for d, target in ((31, 8), (32, 9)):
        order = prod(2**j-1 for j in range(1, d+1))
        k = 0
        while order % 5 == 0:
            order //= 5
            k += 1
        check(k == target)
    print("chains 8 and 9, terminal marks", sorted(marks))


if __name__ == "__main__":
    graph_check()
    forms, walsh = matrix()
    check_lattice(walsh)
    radius(forms)
    converse(walsh)
    linear_test()
