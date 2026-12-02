"""Best possible overlap bound over every regular spread of PG(3,7). Requires NumPy."""
from collections import Counter, defaultdict
from itertools import combinations, product

import numpy as np

from orbit_cover import FIELD, INDEX, ONE, POINTS, Q, ZERO, affine, point, possible_lines


def projective_lines():
    """Enumerate RREF bases and the line determined by each pair of distinct points."""
    bases = []
    lines = []
    for i, j in combinations(range(4), 2):
        pivots = np.zeros((2, 4), dtype=int)
        pivots[0, i] = pivots[1, j] = 1
        free = [(r, k) for r, pivot in enumerate((i, j)) for k in range(pivot+1, 4) if k != j]
        for values in product(range(Q), repeat=len(free)):
            basis = pivots.copy()
            for pos, value in zip(free, values):
                basis[pos] = value
            vectors = [basis[1]] + [basis[0]+t*basis[1] for t in range(Q)]
            points = []
            for v in vectors:
                x, y, z, u = (int(a % Q) for a in v)
                points.append(INDEX[point((x, y), (z, u))])
            lines.append(tuple(sorted(points)))
            bases.append(basis)
    lookup = np.full((len(POINTS), len(POINTS)), -1)
    for i, line in enumerate(lines):
        for u, v in combinations(line, 2):
            lookup[u, v] = lookup[v, u] = i
    return np.array(bases), lines, lookup


def regular_charts():
    """Left cosets of the multiplicative groups of all nonsplit field algebras."""
    def multiply(m, n):
        a, b, c, d = m
        e, f, g, h = n
        return ((a*e+b*g) % Q, (a*f+b*h) % Q, (c*e+d*g) % Q, (c*f+d*h) % Q)

    gl = [m for m in product(range(Q), repeat=4) if (m[0]*m[3]-m[1]*m[2]) % Q]
    indices = {m: i for i, m in enumerate(gl)}
    field_units = [(a, -b % Q, b, a) for a, b in FIELD[1:]]
    algebras = set()
    for m in gl:
        a, b, c, d = m
        det_inv = pow((a*d-b*c) % Q, -1, Q)
        inverse = tuple(k*det_inv % Q for k in (d, -b, -c, a))
        algebras.add(frozenset(multiply(m, multiply(h, inverse)) for h in field_units))
    cosets = []
    for algebra in algebras:
        remaining = set(gl)
        while remaining:
            g = min(remaining)
            coset = {multiply(g, h) for h in algebra}
            remaining -= coset
            cosets.append([indices[h] for h in coset])
    assert len(set(map(frozenset, cosets))) == 882
    return np.array(gl).reshape(-1, 2, 2), np.array(cosets)


def trades(spread, incidence):
    """Every outside transversal is classified by the spread lines it meets."""
    owners = np.empty(len(POINTS), dtype=int)
    owners[incidence[spread]] = np.arange(50)[:, None]
    groups = defaultdict(list)
    # Eight set bits fit in an integer of 50 bits; a member of the spread has just one.
    signatures = np.bitwise_or.reduce(np.left_shift(1, owners[incidence]), axis=1)
    for i, mask in enumerate(signatures.tolist()):
        if mask.bit_count() == 8:
            groups[mask].append(i)
    for mask, opposite in groups.items():
        if len(opposite) == 8:
            kept = [i for j, i in enumerate(spread) if not ((mask >> j) & 1)]
            yield kept + opposite


def analyze():
    bases, lines, joins = projective_lines()
    gl, cosets = regular_charts()
    index = {line: i for i, line in enumerate(lines)}
    eligible, bin_ids, _ = possible_lines()
    infinity = {INDEX[point(ZERO, z)] for z in FIELD[1:]}
    infinity_sites = {p: 42+i for i, p in enumerate(sorted(infinity))}
    labels = np.zeros(len(lines), dtype=np.uint64)
    labels[index[affine(ZERO, ZERO)]] = 1
    labels[index[affine(ZERO, ONE)]] = 2
    for line, a in eligible.items():
        if a is None:
            color = infinity_sites[next(iter(infinity.intersection(line)))]
        else:
            color = 2+bin_ids[a]-len(POINTS)
        labels[index[line]] = 1 << color

    # Dense lookup from a four-vector to its projective point, for fast chart changes.
    keys = np.array([Q**3, Q**2, Q, 1])
    project = np.full(Q**4, -1)
    for p, v in enumerate(POINTS):
        for t in range(1, Q):
            project[int(((t*np.array(v)) % Q) @ keys)] = p
    line_sets = list(map(set, lines))
    pencil = [[i for i, line in enumerate(lines) if p in line] for p in range(len(POINTS))]
    pop_byte = np.array([x.bit_count() for x in range(256)])
    histogram = Counter()
    high_spreads = []
    for b in pencil[0]:
        r = next(p for p in range(len(POINTS)) if p not in line_sets[b])
        for c in pencil[r]:
            if not line_sets[b].isdisjoint(line_sets[c]):
                continue
            # The two graph-basis vectors are rows of B+transpose(m)D.
            frame = (bases[b] + gl.transpose(0, 2, 1) @ bases[c]) % Q
            pts = project[frame @ keys]
            graphs = joins[pts[:, 0], pts[:, 1]]
            assert np.all(graphs >= 0)
            masks = labels[b] | labels[c] | np.bitwise_or.reduce(labels[graphs[cosets]], axis=1)
            shared = pop_byte[masks.view(np.uint8).reshape(-1, 8)].sum(axis=1)
            high_spreads.extend(np.r_[b, c, graphs[cosets[j]]] for j in np.flatnonzero(shared >= 34))
            values, counts = np.unique(shared, return_counts=True)
            histogram.update(dict(zip(map(int, values), map(int, counts))))
    assert sum(histogram.values()) == 57*49*882
    high = max(histogram)
    print(f"{sum(histogram.values())} regular spreads; maximum number of distinct eligible "
          f"classes {high}, attained {histogram[high]} times")
    assert (high, histogram[high]) == (41, 1)
    print("upper tail:", [(i, histogram[i]) for i in range(34, high+1)], flush=True)
    # Two trades change at most 16 lines, so only the 34-class tail can lead to a solution.
    incidence = np.array(lines)
    best = first_steps = second_steps = hits = 0
    for original in high_spreads:
        for derived in trades(original, incidence):
            first_steps += 1
            count = int(np.bitwise_or.reduce(labels[derived])).bit_count()
            best = max(best, count)
            if count >= 42:
                for candidate in trades(derived, incidence):
                    second_steps += 1
                    hits += int(np.bitwise_or.reduce(labels[candidate])).bit_count() == 50
    assert (len(high_spreads), first_steps, best, second_steps, hits) == (858, 300300, 42, 5194, 0)
    print(f"{len(high_spreads)} eligible starting spreads, {first_steps} first trades; "
          f"best intermediate count {best}, {second_steps} second trades required, {hits} hits")


if __name__ == "__main__":
    analyze()
