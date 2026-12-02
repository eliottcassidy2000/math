"""Exact small constructions and integer certificates for the abelian quotient obstruction."""
from itertools import combinations, product


def classical_adjacency(u, v):
    side, i, x = u
    other, j, y = v
    if side == other:
        return i == j and (y-x) % 5 in ((1, 4) if side == 0 else (2, 3))
    return (y-x if side == 0 else x-y) % 5 == i*j % 5


def check_small():
    # The Petersen pentagon and pentagram on these five spokes contract to K5.
    quotient = {tuple(sorted((i, (i+d) % 5))) for i in range(5) for d in (1, 2)}
    assert len(quotient) == 10
    # Zero-based (row, new phase), x+i^2/2 in the notation of the paper.
    def endpoints(i, phase):
        x = (phase-3*i*i) % 5
        return (0, i, x), (1, i, (x+i*i) % 5)

    group = list(product(range(5), repeat=2))
    vertices = [v for pair in group for v in endpoints(*pair)]
    assert len(set(vertices)) == 50
    neighborhoods = {v: {w for w in vertices if classical_adjacency(v, w)} for v in vertices}
    assert all(len(n) == 7 for n in neighborhoods.values())
    for u, v in combinations(vertices, 2):
        assert len(neighborhoods[u] & neighborhoods[v]) == (0 if v in neighborhoods[u] else 1)
    for p in group:
        assert classical_adjacency(*endpoints(*p))
    for p, q in combinations(group, 2):
        u, v = (q[0]-p[0]) % 5, (q[1]-p[1]) % 5
        expected = (u == 0 and v != 0) or (u != 0 and (2*v) % 5 in (u*u % 5, -u*u % 5))
        count = sum(classical_adjacency(a, b) for a in endpoints(*p) for b in endpoints(*q))
        assert count == expected
    print("Petersen K5 and Hoffman–Singleton 25-site Cayley quotient verified")


def check_obstruction():
    # c, x, y are the zero cell and punctured row/column totals on the 5 by 13 quotient.
    counts = [(c, x, y) for c in range(0, 13, 2) for x in range(0, 113, 2)
              for y in range(0, 113, 2) if 112 == 576 - 47*c + 5*x + 13*y]
    assert counts == [(12, 20, 0)]
    # Every inverse-closed four offsets on C13 scale to +/-1,+/-b.
    norm = lambda v: min(v % 13, (-v) % 13)
    representatives = {}
    for a, b in combinations(range(1, 7), 2):
        ratio = b*pow(a, -1, 13) % 13
        representative = min(norm(ratio), norm(pow(ratio, -1, 13)))
        representatives[a, b] = representative
    assert set(representatives.values()) == {2, 3, 5}
    one = (1, -1, 1, -1, 1, 0, 0, 0, 0, 1, -1, 1, -1)
    witnesses = {2: (2, -1, -1, 2, 0, -2, 1, 1, -2, 0, 2, -1, -1), 3: one, 5: one}
    quadratic = {b: 2*sum(x*(x+v[(i+1) % 13]+v[(i+b) % 13]) for i, x in enumerate(v))
                 for b, v in witnesses.items()}
    assert quadratic == {2: -4, 3: -10, 5: -4}
    assert 104*12 - 20*18 > 125*6 - 112
    print("65-cell projection", counts, "negative quadratic tests", quadratic)


def compositions(total, parts):
    if parts == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for rest in compositions(total - first, parts - 1):
            yield (first,) + rest


def check_nonabelian_layers():
    # Tensoring this centered vector with a uniform Sylow-5 layer tests the 13-cell quotient.
    v = (2, 2, 1, 0, -1, -1, -2, -2, -1, -1, 0, 1, 2)
    assert sum(v) == 0
    overlaps = [sum(x*v[(i+b) % 13] for i, x in enumerate(v)) for b in range(13)]
    for zero_count, expected in ((2, 4368), (12, 3003)):
        tested = 0
        keep = []
        for offsets in compositions((112-zero_count)//10, 6):
            tested += 1
            values = [zero_count*overlaps[0] + 10*sum(t*overlaps[j*b % 13]
                      for b, t in enumerate(offsets, 1)) for j in range(1, 7)]
            if all(-18*overlaps[0] <= value <= 12*overlaps[0] for value in values):
                keep.append(offsets)
        assert tested == expected
        if zero_count == 2:
            assert set(keep) == {tuple(1 if i == j else 2 for i in range(6)) for j in range(6)}
        else:
            assert not keep
        print(f"steps inside each Sylow-5 layer {zero_count}: {len(keep)} of {tested} offset patterns remain")


if __name__ == "__main__":
    check_small()
    check_obstruction()
    check_nonabelian_layers()
