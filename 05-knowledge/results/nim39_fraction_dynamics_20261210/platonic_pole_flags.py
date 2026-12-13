"""Verify spherical midpoint flags, paired pole orders, and an equianharmonic torus."""
from collections import Counter
from itertools import combinations, product
from math import isqrt


def prime(n):
    return n >= 2 and all(n % k for k in range(2, isqrt(n) + 1))


def cuboctahedron():
    vertices = [v for v in product((-1, 0, 1), repeat=3) if v.count(0) == 1]
    faces = [(axis, sign) for axis in range(3) for sign in (-1, 1)]
    base = {v: set() for v in vertices}
    for u, v in combinations(vertices, 2):
        if sum((a-b)**2 for a, b in zip(u, v)) == 2:
            base[u].add(v)
            base[v].add(u)
    assert all(len(row) == 4 for row in base.values())
    successful = []
    for choices in product((1, 2), repeat=6):
        degrees = {v: len(neighbors) for v, neighbors in base.items()}
        for (axis, sign), delta in zip(faces, choices):
            diagonal = [v for v in vertices if v[axis] == sign and v[(axis+delta) % 3] == 0]
            assert len(diagonal) == 2
            for v in diagonal:
                degrees[v] += 1
        if set(degrees.values()) == {5}:
            successful.append(choices)
    assert successful == [(1,) * 6, (2,) * 6]


def medial_torus(period):
    directions = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))
    faces = set()

    def triangle(a, b, c):
        faces.add(tuple(sorted((a, b, c))))

    for u in product(range(period), repeat=2):
        neighbors = [((u[0]+x) % period, (u[1]+y) % period) for x, y in directions]
        midpoints = [tuple(sorted((u, v))) for v in neighbors]
        for i, v in enumerate(neighbors):
            j = (i + 1) % 6
            triangle(midpoints[i], midpoints[j], tuple(sorted((v, neighbors[j]))))
        triangle(midpoints[0], midpoints[2], midpoints[4])
        for i in (0, 2, 4):
            triangle(midpoints[i], midpoints[(i+1) % 6], midpoints[(i+2) % 6])
    incidences = Counter(e for face in faces for e in combinations(face, 2))
    degrees = Counter(v for edge in incidences for v in edge)
    assert set(incidences.values()) == {2} and set(degrees.values()) == {6}
    assert len(degrees) == 3 * period**2 and len(faces) == 6 * period**2


def icosahedral_fans():
    # Signed 2 denotes ±phi; the ordered pair in dot encodes a + b*phi.
    group = [(j, signs) for j in range(3)
             for signs in product((-1, 1), repeat=3) if signs[0] * signs[1] * signs[2] == 1]

    def act(g, v):
        j, signs = g
        return tuple(signs[i] * v[(i + j) % 3] for i in range(3))

    def dot(u, v):
        constant = golden = 0
        for a, b in zip(u, v):
            z = a * b
            sign = (z > 0) - (z < 0)
            if abs(z) in (1, 4):
                constant += sign
            if abs(z) in (2, 4):
                golden += sign
        return constant, golden

    base = (0, 1, 2)
    vertices = [act(g, base) for g in group]
    neighbors = {i: {j for j, v in enumerate(vertices) if dot(u, v) == (0, 1)}
                 for i, u in enumerate(vertices)}
    def edges(i, j):
        return tuple(sorted((i, j)))
    profiles = Counter()
    for w in neighbors[vertices.index(base)]:
        fans = [vertices.index(act(g, vertices[w])) for g in group]
        faces = set()
        for i, j, k in combinations(range(12), 3):
            if j in neighbors[i] and k in neighbors[j] and i in neighbors[k]:
                faces.add(tuple(sorted((edges(i, j), edges(j, k), edges(k, i)))))
        for i, fan in enumerate(fans):
            for j, k in combinations(neighbors[i] - {fan}, 2):
                if j in neighbors[k]:
                    faces.add(tuple(sorted((edges(i, j), edges(i, k), edges(i, fan)))))
        all_edges = Counter(edge for face in faces for edge in combinations(face, 2))
        degrees = Counter(v for edge in all_edges for v in edge)
        assert len(faces) == 56 and len(all_edges) == 84 and set(all_edges.values()) == {2}
        hist = tuple(sorted(Counter(degrees.values()).items()))
        profiles[hist] += 1
        if hist == ((5, 12), (6, 18)):
            pentagons = {v for v in degrees if degrees[v] == 5}
            touching = {v: {u for u in pentagons if tuple(sorted((u, v))) in all_edges}
                        for v in pentagons}
            assert all(len(adjacent) == 2 for adjacent in touching.values())
            components = []
            while pentagons:
                region = {pentagons.pop()}
                while True:
                    extra = set.union(*(touching[v] for v in region)) - region
                    if not extra:
                        break
                    region.update(extra)
                pentagons -= region
                components.append(len(region))
                assert tuple(sorted(region)) in faces
            assert sorted(components) == [3, 3, 3, 3]
    assert profiles == {((4, 6), (6, 24)): 2,
                        ((5, 12), (6, 18)): 2,
                        ((5, 24), (8, 6)): 1}


def ray():
    norms = set()
    for j in range(12):
        v = 3 + 3**j
        f = 2 * v - 4
        primal, dual = v - 1, f - 1
        assert dual == 2 * 3**j + 1 and primal == (dual + 3) // 2
        if prime(dual):
            half_signs = [pow(step, (dual - 1) // 2, dual) for step in range(1, (dual+1)//2)]
            assert 3 + 2*sum(a != b for a, b in zip(half_signs, half_signs[1:])) == primal
        assert (12 % v == 0) == (j <= 2)
        for peak in (max(1, v-4), max(1, f-4)):
            assert (peak & (peak-1) == 0) == (j <= 2)
            if j <= 2:
                order = 2**peak + 1
                assert prime(order)
                norms.add(order)
    for depth in range(1, 7):
        tick = 3**(depth - 1)
        modulus = 3**depth
        assert pow(2, tick, modulus) == modulus - 1
        assert all(pow(2, k, modulus) != modulus - 1 for k in range(1, tick))
    assert (2**9 + 1) // 27 == 19
    assert norms == {3, 5, 17, 257, 65537}
    assert not prime(2 * 3**3 + 1)
    assert prime(3**4 + 2) and prime(2 * 3**4 + 1)


if __name__ == "__main__":
    cuboctahedron()
    icosahedral_fans()
    medial_torus(5)
    ray()
    print("Verified both cuboctahedral choices, all five icosahedral fans, the 75-vertex torus, and five norm primes.")
