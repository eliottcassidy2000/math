"""Exact small checks of the Walsh, order-four and Clebsch cut arguments."""
from collections import Counter
from itertools import combinations, product


def edges(order, adjacent):
    return [(i, j) for i in range(order) for j in range(i) if adjacent(i, j)]


def min_mono(order, pairs):
    return min(sum(((s >> u) ^ (s >> v)) & 1 == 0 for u, v in pairs)
               for s in range(1 << (order - 1)))


def clebsch():
    directions = (1, 2, 4, 8, 15)
    pairs = edges(16, lambda a, b: a ^ b in directions)
    assert len(pairs) == 40
    neighbors = [sum(1 << (i ^ s) for s in directions) for i in range(16)]
    independent = {0}
    for v in range(16):
        independent.update([mask | (1 << v) for mask in independent if not mask & neighbors[v]])
    alpha = max(mask.bit_count() for mask in independent)
    assert alpha == 5
    maximal = {s for s in independent if s.bit_count() == 5}
    translates = {sum(1 << (a ^ d) for d in directions) for a in range(16)}
    assert maximal == translates and len(translates) == 16
    assert max((x & y).bit_count() for x,y in combinations(translates, 2)) == 2
    costs = [sum((a & s).bit_count() % 2 == 0 for s in directions) for a in range(16)]
    best = [a for a, value in enumerate(costs) if value == min(costs)]
    assert len(best) == 5 and min(costs) == 1
    assert all(sum((a & s).bit_count() % 2 == 0 for a in best) == 1 for s in directions)
    assert min_mono(16, pairs) == 8
    print("Clebsch: vertices 16, edges 40, independence 5, beta 8; five best characters", best)
    vertices = [0, 1, 3, 7, 15]
    assert sorted(vertices[i] ^ vertices[(i + 1) % 5] for i in range(5)) == list(directions)
    print("Pentagon partial sums", vertices, "give LM = 16 for t=1, and 16*t^2 for t-fold blowups")


def dihedral_controls():
    elements = list(product(range(4), range(2)))
    def mul(x, y):
        return ((x[0] + (-1)**x[1] * y[0]) % 4, x[1] ^ y[1])
    def inv(x):
        return (((-1)**(x[1]+1)*x[0]) % 4, x[1])
    special = {(0,1), (1,1), (2,0)}
    counts = Counter()
    for size in range(8):
        for row in combinations(elements[1:], size):
            support = set(row)
            if any(inv(s) not in support for s in support):
                continue
            if any(mul(a,b) in support for a in support for b in support):
                continue
            normal = all(mul(mul(g,s),inv(g)) in support for g in elements for s in support)
            pairs = edges(8, lambda i,j: mul(inv(elements[i]),elements[j]) in support)
            cost = min_mono(8, pairs)
            if normal:
                # Four linear characters and the real two-dimensional reflection representation.
                eigen = [sum((-1)**(a*x+b*y) for x,y in support)
                         for a,b in product(range(2),repeat=2)]
                eigen.append(sum([1,0,-1,0][x] for x,y in support if y == 0))
                assert cost == 2 * (size + min(eigen))
            if support == special:
                assert not normal and cost == 2
            counts[normal] += 1
    wagner = edges(8, lambda a,b: (a-b) % 8 in (1,4,7))
    assert min_mono(8, wagner) == 2
    print("Triangle-free D8 direction sets including empty:", counts[True], "normal,", counts[False], "other")
    print("Wagner on Z/8 and D8: beta=2, spectral lower bound 4-2*sqrt(2)")


def abelian_four_controls():
    # All 16-vertex Cayley graphs on Z4^2 with no triangles. All characters yield real signs.
    V = list(product(range(4), repeat=2))
    atoms = sorted({tuple(sorted({(i,j),((-i)%4,(-j)%4)})) for i,j in V[1:]})
    total = 0
    for mask in range(1 << len(atoms)):
        S = {s for i,atom in enumerate(atoms) if mask & (1<<i) for s in atom}
        if any(((a+c)%4,(b+d)%4) in S for a,b in S for c,d in S):
            continue
        vals = [sum((1,0,-1,0)[(u*a+v*b)%4] for a,b in S) for u,v in V]
        u,v = V[vals.index(min(vals))]
        sign = {(i,j):(1,1,-1,-1)[(u*i+v*j)%4] for i,j in V}
        mono = sum(sign[i,j] == sign[(i+a)%4,(j+b)%4] for i,j in V for a,b in S)//2
        assert mono == 4*(len(S)+min(vals)) and 25*mono <= 256
        total += 1
    print("Triangle-free Z4 x Z4 Cayley graphs checked, including empty:", total)


def phase_controls():
    P = (1, 2, 4, 8, 15)
    def phase(q):
        return (3 if q & 1 else 0) ^ (5 if q & 2 else 0) ^ (7 if q & 4 else 0) ^ (9 if q & 8 else 0)
    S = {16*q + (p ^ phase(q)) for q in range(14) for p in (P if q < 12 else P[:3])}
    assert len(S) == 66 and all((a ^ b) not in S for a in S for b in S)
    assert {((v & 15) ^ phase(v >> 4)) for v in S} == set(P)
    # In the last active column the assigned phase contradicts additivity on 1,2,4.
    phases = {0:0, 1:0, 2:0, 4:0, 7:1}
    hostile = {16*q + (p ^ v) for q,v in phases.items() for p in P}
    assert len(hostile) == 25 and all((a ^ b) not in hostile for a in hostile for b in hostile)
    assert phases[1] ^ phases[2] ^ phases[4] != phases[7]
    print("Phase gluing: positive 66/256; sum-free hostile 25/128 has incompatible full fibers.")


if __name__ == "__main__":
    clebsch()
    dihedral_controls()
    abelian_four_controls()
    phase_controls()
    c13 = edges(13, lambda a,b: (a-b) % 13 in (1,5,8,12))
    assert len(c13) == 26 and min_mono(13, c13) == 6
    print("Circulant C13(1,5): beta=6 on 26 edges, obstructing a Clebsch homomorphism.")
