"""Branch, trace and rotation-system controls for HOPF.md, using exact arithmetic."""
from fractions import Fraction
from itertools import permutations, product
from pathlib import Path
from runpy import run_path


def cycles(p):
    seen = set()
    parts = []
    for v in range(len(p)):
        if v in seen:
            continue
        orbit = []
        while v not in seen:
            seen.add(v)
            orbit.append(v)
            v = p[v]
        parts.append(orbit)
    return parts


def compose(p, q):
    return [p[i] for i in q]


def matching(n, edges):
    p = list(range(n))
    for a, b in edges:
        p[a], p[b] = b, a
    return p


def genus_by_cycles(degree, branch_perms):
    twice = 2 - 2*degree + sum(degree - len(cycles(p)) for p in branch_perms)
    assert twice % 2 == 0
    return twice // 2


def lift_to_double(p, flip):
    """Monodromy on pairs (sheet, base double-cover sign)."""
    return [2*j + (s ^ flip) for j in p for s in (0, 1)]


def check_rotation(rotation, edges, blue):
    n = len(rotation)
    alpha = matching(n, edges)
    b = matching(n, [e for e, bit in zip(edges, blue) if bit])
    k = matching(n, [e for e, bit in zip(edges, blue) if not bit])
    assert compose(b, k) == alpha == compose(k, b)
    vertex, faces = cycles(rotation), cycles(compose(rotation, alpha))
    graph_genus = 1 + (len(edges)-len(vertex)-len(faces))//2
    face_perm = compose(rotation, alpha)
    inverse = sorted(range(n), key=face_perm.__getitem__)
    branch = (rotation, b, k, inverse)
    assert genus_by_cycles(n, branch) == graph_genus
    outcomes = []
    for mask in ((0, 1, 1, 0), (1, 0, 0, 1)):
        lifted = [lift_to_double(p, bit) for p, bit in zip(branch, mask)]
        outcomes.append(genus_by_cycles(2*n, lifted))
    odd_faces = sum(len(f) % 2 for f in faces)
    assert outcomes == [2*graph_genus-1+len(edges),
                        2*graph_genus-1+(len(vertex)+odd_faces)//2]
    face_degrees = {d: len(f) for f in faces for d in f}
    curvatures = [1-Fraction(len(v), 2)+sum(Fraction(1, face_degrees[d]) for d in v)
                  for v in vertex]
    assert sum(curvatures) == 2-2*graph_genus
    return graph_genus, outcomes, sorted(map(len, faces))


def cyclic_permutation(parts):
    p = list(range(sum(map(len, parts))))
    for part in parts:
        for i, d in enumerate(part):
            p[d] = part[(i+1) % len(part)]
    return p


def cubics(d, p):
    return p + 1 - (1 + sum((y*y-x*x*x+d*d*x) % p == 0
                             for x in range(p) for y in range(p)))


def check_moving_branches():
    assert [cubics(d, 13) for d in (1, 6)] == [6, -6]
    for i in range(1, 9):
        a = 6*i*i
        for s in (-a, a):
            assert (s*s+1)*(s*s-6*s+1)*(s*s+6*s+1) != 0
        for t in map(Fraction, range(-3, 5)):
            w_sq = t**4 - a*a
            x = t*t/i**2
            y_sq = t*t*w_sq/i**6
            assert y_sq == x**3-36*x
            d = (t**4+1)*(t**4-6*t*t+1)*(t**4+6*t*t+1)
            assert d**3*y_sq == (d*x)**3 - 36*d*d*(d*x)
    for m in range(1, 9):
        cover_degree = 2**(m+1)
        chi_t = 2*cover_degree-(12+4*m)*(cover_degree//2)
        chi_s = 4*cover_degree-(8+2*m)*cover_degree
        assert chi_s == chi_t == 2-2*(1+2**(m+1)*(m+2))
        assert chi_t//2 == 2-2*(1+2**m*(m+2))


def check_boards():
    count = 0
    for degree in (1, 3, 5):
        edges = list(zip(range(degree), range(degree, 2*degree)))
        for tail in permutations(range(degree+1, 2*degree)):
            rotation = cyclic_permutation([tuple(range(degree)), (degree, *tail)])
            for blue in product((0, 1), repeat=degree):
                g, lifts, faces = check_rotation(rotation, edges, blue)
                if degree == 3:
                    assert (g, lifts, faces) in ((0, [2, 0], [2, 2, 2]), (1, [4, 2], [6]))
                count += 1
    print('Verified', count, 'rotated, colored dipoles; all colorings and cyclic orders '
          'at the second vertex for 1, 3, or 5 edges.')



def gray_index(word):
    rank = 0
    while word:
        rank ^= word
        word >>= 1
    return rank


def tournament_surface(fibers, pairing, key):
    degree = len(pairing)
    rotation = [None] * degree
    for fiber in fibers:
        ring = sorted(fiber, key=key)
        for i, word in enumerate(ring):
            rotation[word] = ring[(i+1) % len(ring)]
    unreached = set(range(degree))
    stack = [unreached.pop()]
    while stack:
        word = stack.pop()
        for neighbor in (rotation[word], pairing[word]):
            if neighbor in unreached:
                unreached.remove(neighbor)
                stack.append(neighbor)
    assert not unreached
    faces = cycles(compose(rotation, pairing))
    return len(faces), 1 + (degree//2-len(fibers)-len(faces))//2


def check_tournaments():
    earlier = Path(__file__).resolve().parent.parent / 'seven_vertex_tiling_gaps_paley_flags_20261130'
    get_operations = run_path(str(earlier / 'replay.py'))['masks']
    expected = {
        3: (2, 1, 1, 0, 1, 0), 4: (4, 2, 2, 0, 2, 0),
        5: (12, 8, 4, 9, 2, 10), 6: (56, 32, 18, 220, 10, 224),
        7: (456, 256, 144, 7893, 62, 7934),
    }
    for n, result in expected.items():
        free, make_rows, paths, encode, reflection = get_operations(n)
        size = 1 << len(free)
        seen = set()
        fibers = []
        for word in range(size):
            if word not in seen:
                rows = make_rows(word)
                fiber = {encode(rows, p) for p in paths(rows)}
                assert not seen.intersection(fiber) and len(fiber) % 2
                seen.update(fiber)
                fibers.append(fiber)
        assert len(seen) == size
        pairing = [size-1-word for word in range(size)]
        blue = sum(reflection(word) == word for word in range(size))//2
        row = (len(fibers), blue, *tournament_surface(fibers, pairing, int),
               *tournament_surface(fibers, pairing, gray_index))
        assert row == result
        print('tournament order, classes, blue edges, numerical faces/genus, Gray faces/genus:', n, *row)


if __name__ == '__main__':
    check_moving_branches()
    check_boards()
    check_tournaments()
    print('Trace pair at 13:', cubics(1, 13), cubics(6, 13))
