"""Exact walk moments, icosahedral face normals, and the six switch profiles."""
from collections import Counter
from functools import cache
from itertools import combinations, permutations
from math import comb, gcd

LEAVES = tuple(range(1, 6))
DUADS = tuple(combinations(LEAVES, 2))
EDGES = tuple(combinations(range(6), 2))
REPS = (0, 64, 128, 320, 1280, 1312)


def permutation_sign(seq):
    return (-1) ** sum(a > b for a, b in combinations(seq, 2))


def voltage(u, v):
    if set(u).intersection(v):
        return 0
    i, = set(LEAVES).difference(u, v)
    return permutation_sign((i, *u, *v))


def product(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def scalar_walks():
    b = [[voltage(u, v) for v in DUADS] for u in DUADS]
    square = product(b, b)
    incidence = [[int(k == j) - int(k == i) for i, j in DUADS] for k in LEAVES]
    gram = product(list(zip(*incidence)), incidence)
    assert all(square[i][j] == 5*(i == j) - gram[i][j]
               for i in range(10) for j in range(10))
    assert product(square, b) == [[5*x for x in row] for row in b]
    # Numerators of normalized dot products in the ring Z[sqrt(5)], divided by 3.
    def dot(v, w):
        i, s = v
        j, t = w
        return (3*s*t if i == j else s*t*square[i][j], s*t*b[i][j])
    faces = set()
    for route in permutations(range(10), 5):
        if route[0] != min(route) or route[1] > route[-1]:
            continue
        current = 1
        vertices = []
        for i, j in zip(route, route[1:] + route[:1]):
            vertices.append((i, current))
            current *= b[i][j]
        if current == 1:
            faces.add(tuple(sorted(vertices)))
            faces.add(tuple(sorted((i, -s) for i, s in vertices)))
    assert len(faces) == 12
    normal_gram = Counter()
    for f in faces:
        for g in faces:
            a, t = map(sum, zip(*(dot(v,w) for v in f for w in g)))
            normal_gram[a, t] += 1
    assert normal_gram == {(25,10):12, (-25,-10):12, (10,5):60, (-10,-5):60}
    print("Face-normal Gram data in thirds", sorted(normal_gram.items()))


def measurements(mask, root):
    a = [[0]*6 for _ in range(6)]
    for i,(u,v) in enumerate(EDGES):
        a[u][v] = 1 if mask >> i & 1 else -1
        a[v][u] = -a[u][v]
    @cache
    def pf(vertices):
        if not vertices:
            return 1
        return sum((-1)**(i+1)*a[vertices[0]][vertices[i]]*
                   pf(vertices[1:i]+vertices[i+1:]) for i in range(1,len(vertices)))
    full = tuple(range(6))
    diamonds = {q for q in combinations(full,4) if abs(pf(q)) == 3}
    order = [root] + [v for v in full if v!=root]
    leaves = order[1:]
    normalized = {(i,j): a[root][i]*a[i][j]*a[root][j] for i,j in combinations(leaves,2)}
    t = list(normalized.values())
    spoke = permutation_sign(order)
    for i in leaves:
        spoke *= a[root][i]
    rowsums = [spoke*t[i]*sum(voltage(u,v)*s for v,s in zip(DUADS,t))
               for i,u in enumerate(DUADS)]
    assert sum(rowsums) == 2*pf(full)
    energy = sum(x*x for x in rowsums)
    assert energy == 10 + 8*sum(root in q for q in diamonds)
    if root == 0:
        signed = 0
        for tail in permutations(range(1,6)):
            if tail[0] > tail[-1]:
                continue
            cycle = (0,*tail)
            term = 1
            for i,j in zip(cycle, cycle[1:]+cycle[:1]):
                term *= a[i][j]
            signed += term
        assert 2*signed == 8*len(diamonds) - 15 - pf(full)**2
    return abs(pf(full)), len(diamonds), energy


def minor_formula(m):
    # Mixed signs ensure the larger minors need their true magnitudes.
    a = [[0]*(m+1) for _ in range(m+1)]
    state = 35017
    for i,j in combinations(range(m+1),2):
        state = (1664525*state + 1013904223) % 2**32
        a[i][j] = 1 if i == 0 or state >> 31 else -1
        a[j][i] = -a[i][j]
    @cache
    def pf(vertices):
        if not vertices:
            return 1
        return sum((-1)**(i+1)*a[vertices[0]][vertices[i]]*
                   pf(vertices[1:i]+vertices[i+1:]) for i in range(1,len(vertices)))
    leaves = set(range(1,m+1))
    r = (m-1)//2
    numerator = 0
    for u in combinations(sorted(leaves),r):
        remainder = leaves.difference(u)
        for omitted in remainder:
            v = tuple(sorted(remainder-{omitted}))
            numerator += permutation_sign((omitted,*u,*v))*pf(u)*pf(v)
    assert numerator == comb(r,r//2)*pf(tuple(range(m+1)))


def axis(m):
    # tr(R^j B) requires only the maximum independent sets of one odd cycle.
    # For nonunits several odd cycles cannot support half the labels.
    half = (m-1)//2
    assert m % 2 == 1
    for j in range(1,m):
        g = gcd(j,m)
        if g != 1:
            assert g*((m//g-1)//2)<half
            continue
        base = {(2*t*j) % m for t in range(half)}
        total = 0
        for shift in range(m):
            u = sorted((x+shift)%m for x in base)
            moving = [(x+j)%m for x in u]
            v = sorted(moving)
            missing, = set(range(m)).difference(u,v)
            total += permutation_sign((missing,*u,*v))*permutation_sign(moving)
        assert abs(total) == m
        if j==1:
            orientation = total//m
        # The conjugating label permutation changes the volume orientation.
        multiplier = permutation_sign([(j*x)%m for x in range(m)])
        assert total == m*orientation*multiplier
    print("axis",m,"eigenspace dimension",comb(m-1,half)//2)


if __name__ == '__main__':
    scalar_walks()
    signatures = {}
    for mask in REPS:
        values = [measurements(mask,r) for r in range(6)]
        pfaffian, diamonds, _ = values[0]
        energy = sorted({v[2] for v in values})
        print(mask,"|Pf|",pfaffian,"diamonds",diamonds,"S2",energy)
        for q in energy:
            assert (pfaffian,q) not in signatures
            signatures[pfaffian,q] = mask
    for m in (5,9,13):
        minor_formula(m)
    for m in (3,5,7,9,11,13,17,21,105):
        axis(m)
