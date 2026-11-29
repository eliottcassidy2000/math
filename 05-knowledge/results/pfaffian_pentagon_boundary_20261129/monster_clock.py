"""Compute the two return primes and identify the projective dodecahedron."""
from collections import deque
from itertools import combinations
from math import gcd, prod

MONSTER = {2:46, 3:20, 5:9, 7:6, 11:2, 13:3, 17:1, 19:1, 23:1,
           29:1, 31:1, 41:1, 47:1, 59:1, 71:1}
BABY = {2:41, 3:13, 5:6, 7:2, 11:1, 13:1, 17:1, 19:1, 23:1, 31:1, 47:1}


def order(a, p):
    x = a % p
    assert x
    d = 1
    while x != 1:
        x = a*x % p
        d += 1
    return d


def projective_model():
    vertices = tuple(range(12))     # 11 denotes infinity
    r = tuple(4*x % 11 for x in range(11)) + (11,)
    s = tuple(11 if x == 3 else (3*x+1)*pow(x-3, -1, 11) % 11
              for x in range(11)) + (3,)
    group, queue = {vertices}, deque([vertices])
    while queue:
        u = queue.popleft()
        for g in (r, s):
            product = tuple(g[x] for x in u)
            if product not in group:
                group.add(product)
                queue.append(product)
    assert len(group) == 60
    edges = {tuple(sorted((g[0], g[1]))) for g in group}
    assert len(edges) == 30
    faces = [set(t) for t in combinations(vertices, 3)
             if all(e in edges for e in combinations(t, 2))]
    assert len(faces) == 20
    dual = {tuple(sorted((u,v))) for u,v in combinations(range(20),2)
            if len(faces[u] & faces[v]) == 2}
    # G(10,2), first ten on the outer cycle, then the ten inner sites.
    face_index = (0,1,4,15,14,16,17,10,8,5,3,7,2,18,11,19,13,9,12,6)
    standard = {(i, (i+1)%10) for i in range(10)}
    standard |= {(i,10+i) for i in range(10)}
    standard |= {(10+i,10+(i+2)%10) for i in range(10)}
    assert dual == {tuple(sorted((face_index[u],face_index[v]))) for u,v in standard}
    orbit_lengths = []
    perm = {i: faces.index({r[x] for x in f}) for i,f in enumerate(faces)}
    visited = set()
    for i in range(20):
        if i in visited:
            continue
        j, length = i, 0
        while j not in visited:
            visited.add(j)
            j = perm[j]
            length += 1
        orbit_lengths.append(length)
    assert orbit_lengths == [5]*4
    print('Orbit graph and dual:', len(group), len(edges), len(faces), orbit_lengths)
    return tuple(frozenset(f) for f in faces)


if __name__ == '__main__':
    small = (2,3,5,7,11,13)
    gaps = [MONSTER[p]-BABY[p] for p in small]
    ratio, index = prod(gaps), prod([gaps[0]-1]+gaps[1:])
    assert ratio == 840 and index == 672 and ratio-13**2 == index-1 == 11*61
    assert gcd(13**2-4, ratio-4) == 11
    assert (order(ratio,11),order(ratio,61)) == (5,3)
    primes = [n for n in range(2,100) if all(n%d for d in range(2,int(n**0.5)+1))]
    outside = sorted(set(primes)-MONSTER.keys())
    assert len(primes) == 25 and outside == [37,43,53,61,67,73,79,83,89,97]
    assert {p for p in (2,3,5,7,11,13) if any((x*x-x-1)%p == 0
                and order(x,p) == 5 for x in range(1,p))} == {11}
    print('Valuation products and return orders:', ratio, index, order(ratio,11), order(ratio,61))
    projective_model()
