"""Verify all rooted contact shapes of the Petersen and Hoffman–Singleton graphs."""
from collections import Counter
from itertools import combinations


def require(condition, message):
    if not condition:
        raise ValueError(message)


def bits(sites):
    return sum(1 << i for i in sites)


def graph(vertices, adjacent):
    return [{j for j, v in enumerate(vertices) if i != j and adjacent(u, v)}
            for i, u in enumerate(vertices)]


def hoffman_singleton(u, v):
    side, row, phase = u
    other, col, target = v
    if side == other:
        return row == col and (target - phase) % 5 in (1 + side, 4 - side)
    return (target - phase if side == 0 else phase - target) % 5 == row * col % 5


def pentagons(neighbors):
    def grow(path):
        if len(path) == 5:
            if path[0] in neighbors[path[-1]] and path[1] < path[-1]:
                yield path
            return
        for v in neighbors[path[-1]]:
            if v > path[0] and v not in path:
                yield from grow(path + (v,))

    for v in range(len(neighbors)):
        yield from grow((v,))


def port_edges(mask):
    return [(i, j) for i in range(5) for j in range(i)
            if mask >> i & 1 and mask >> j & 1 and (i - j) in (2, 3)]


def edge_bit(i, j):
    return 1 << (i * 5 + j)


def subset_moments(d, f):
    q = d - 2
    r = d * (d - 1) ** 2 // 2
    count = (d * d + 1) * r // 5
    b = count - 5 * r + 4 + 5 * d * q
    moments = []
    for mask in range(32):
        k = mask.bit_count()
        e = len(port_edges(mask))
        if k == 0:
            value = b
        elif k == 1:
            value = q * (r - d * d + 4)
        elif k == 2:
            value = 2 * q**3 - 2 * q**2 + q if e else q**3
        elif k == 3:
            value = 3 * q**2 - 2 * q if e == 2 else q**2
        elif k == 4:
            value = q
        else:
            value = f
        moments.append(value)
    return moments


def exact_masks(d, f):
    m = subset_moments(d, f)
    return [sum((-1) ** ((t ^ s).bit_count()) * m[t]
                for t in range(32) if s & t == s) for s in range(32)]


def expected_shapes(d, f):
    q = d - 2
    exact = exact_masks(d, f)
    shapes = Counter()
    for s, number in enumerate(exact):
        possible = port_edges(s)
        full = sum(edge_bit(i, j) for i, j in possible)
        if s.bit_count() == 2 and possible:
            shapes[s, 0] = q * (q - 1) * (q - 3)
            shapes[s, full] = number - shapes[s, 0]
        elif s.bit_count() == 3 and len(possible) == 2:
            for i, j in possible:
                shapes[s, edge_bit(i, j)] = q * (q - 1)
            shapes[s, full] = number - 2 * q * (q - 1)
        else:
            shapes[s, full] = number
    return +shapes


def verify_graph(neighbors):
    d = len(neighbors[0])
    require(len(neighbors) == d**2 + 1 and all(len(row) == d for row in neighbors),
            "Moore parameters")
    for i, j in combinations(range(len(neighbors)), 2):
        require((j in neighbors[i]) + len(neighbors[i] & neighbors[j]) == 1,
                "Moore two-step routes")
    pentas = list(pentagons(neighbors))
    masks = [bits(c) for c in pentas]
    nb = [bits(a) for a in neighbors]
    for c, base in zip(pentas, masks):
        measured = Counter()
        for partner in masks:
            if base & partner:
                continue
            contacts = [nb[v] & partner for v in c]
            require(all(t.bit_count() <= 1 for t in contacts), "Contact matching")
            mask = bits(i for i, t in enumerate(contacts) if t)
            adjacent_ports = sum(edge_bit(i, j) for i in range(5)
                                 for j in range(i) if contacts[i] and contacts[j]
                                 and nb[contacts[i].bit_length() - 1] & contacts[j])
            measured[mask, adjacent_ports] += 1
        f = 0
        for start in neighbors[c[0]] - set(c):
            v = start
            for i in (2, 4, 1, 3, 0):
                v, = (neighbors[c[i]] - set(c)) & neighbors[v]
            f += v == start
        require(measured == expected_shapes(d, f), "Labeled contact shape")
    print(f"Degree {d}: all {len(pentas)} base pentagons and all labeled contact shapes passed.")


def degree57():
    for f in range(56):
        exact = exact_masks(57, f)
        totals = [sum(exact[s] for s in range(32) if s.bit_count() == k) for k in range(6)]
        require(totals == [36383149-f, 18933475+5*f, 2287450-10*f,
                           58850+10*f, 275-5*f, f], "Degree-57 inventory")
        joint = Counter()
        for (s, t), count in expected_shapes(57, f).items():
            k = s.bit_count()
            if k in (2, 3):
                joint[k, k*(k-1)//2 - len(port_edges(s)), t.bit_count()] += count
        require(joint == {(2, 1, 0): 757625-5*f, (2, 0, 1): 757625-5*f,
                          (2, 0, 0): 772200, (3, 2, 1): 14575+5*f,
                          (3, 1, 2): 14575+5*f, (3, 1, 1): 29700}, "Joint inventory")
    print("Degree 57: all six coefficients and the six joint refinements verified symbolically")
    print("by their affine dependence on f and direct substitution at f=0,...,55.")


if __name__ == "__main__":
    petersen = graph(list(combinations(range(5), 2)), lambda u, v: not set(u) & set(v))
    hs = graph([(s, i, z) for s in range(2) for i in range(5) for z in range(5)],
               hoffman_singleton)
    for model in (petersen, hs):
        verify_graph(model)
    degree57()
