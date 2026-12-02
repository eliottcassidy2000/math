"""Exact regular-spread test over prime fields, with a full order-two control."""
from collections import Counter
from itertools import combinations, product


def binary_completion(centers, stars):
    """Force each PG(3,2) star from its compatibility with five given stars."""
    points = set(range(1, 16))
    lines = {frozenset((a, b, a ^ b)) for a, b in combinations(points, 2)}

    def spread_covers(remaining):
        if not remaining:
            yield frozenset()
            return
        point = min(remaining)
        for line in lines:
            if point in line and line <= remaining:
                for others in spread_covers(remaining - line):
                    yield others | {line}

    def point_set(frame):
        a, b = (sum(bit << i for i, bit in enumerate(v)) for v in frame)
        return frozenset((a, b, a ^ b))

    givens = {point_set(c): {point_set(b) for b in s} for c, s in zip(centers, stars)}
    spreads = list(spread_covers(points))
    assert len(spreads) == 56 and len(givens) == 5
    chosen = {}
    for line in lines:
        compatible = []
        for spread in spreads:
            if line not in spread:
                continue
            if line in givens and spread != givens[line]:
                continue
            if all(line == c or ((line in known) == (c in spread) and
                   len(spread & known) == (2 if c in spread else int(line.isdisjoint(c))))
                   for c, known in givens.items()):
                compatible.append(spread)
        assert len(compatible) == 1
        chosen[line] = compatible[0]

    graph = {p: {line for line in lines if p in line} for p in points}
    graph.update({line: set(line) | (chosen[line] - {line}) for line in lines})
    assert all(len(neighbors) == 7 for neighbors in graph.values())
    for x, y in combinations(graph, 2):
        assert (x in graph[y]) == (y in graph[x])
        assert len(graph[x] & graph[y]) == int(y not in graph[x])
    print("q=2: unique completion, all 1225 vertex pairs checked")


def analyze(q):
    """Enumerate the regular spreads through one parent and its marked child."""
    matrices = list(product(range(q), repeat=4))
    def det(m):
        return (m[0] * m[3] - m[1] * m[2]) % q

    invertible = [m for m in matrices if det(m)]
    def mul(a, b):
        x, y, z, t = a
        u, v, w, s = b
        return ((x*u+y*w) % q, (x*v+y*s) % q, (z*u+t*w) % q, (z*v+t*s) % q)

    def inv(a):
        x, y, z, t = a
        unit = pow(det(a), -1, q)
        return tuple(k*unit % q for k in (t, -y, -z, x))

    def line(u, v):
        """Unique reduced basis of a two-dimensional subspace."""
        i = next(k for k in range(4) if u[k] or v[k])
        if not u[i]:
            u, v = v, u
        u = tuple(x*pow(u[i], -1, q) % q for x in u)
        v = tuple((y-v[i]*x) % q for x, y in zip(u, v))
        j = next(k for k in range(4) if v[k])
        v = tuple(y*pow(v[j], -1, q) % q for y in v)
        u = tuple((x-u[j]*y) % q for x, y in zip(u, v))
        return u, v

    def graph(m):
        x, y, z, t = m
        return line((1, 0, x, z), (0, 1, y, t))

    # Multiplication by a+b*i in F_q[i], where i²=trace*i+constant.
    trace, constant = {2: (1, 1), 3: (0, 2), 5: (0, 2), 7: (0, 6)}[q]
    field = [(a, constant*b % q, b, (a+trace*b) % q) for a, b in product(range(q), repeat=2)]
    conjugation = (1, trace, 0, q-1)
    infinity = line((0, 0, 1, 0), (0, 0, 0, 1))
    centers = [graph(a) for a in field]
    root = {infinity, *centers}
    bins = [{graph(tuple((x+y) % q for x, y in zip(a, mul(b, conjugation))))
             for b in field} for a in field]
    stars = [s | {infinity} for s in bins]
    assert len(set.union(*bins)) == q**4
    assert all(len(s) == q*q+1 and root & s == {infinity, c} for s, c in zip(stars, centers))
    child = graph(conjugation)
    def in_new_axes(m):
        # (v,0)+(mv,conjugate(mv)) in the parent and child axes.
        x, y, z, t = m
        a, b, c, d = mul(conjugation, m)
        return line(((1+x) % q, z, a, c), (y, (1+t) % q, b, d))

    axis_graphs = {m: in_new_axes(m) for m in invertible}
    algebras = {frozenset(mul(g, mul(h, inv(g))) for h in field[1:]) for g in invertible}
    target = [2] + [int(bool(det(tuple((x-y) % q for x, y in zip(a, conjugation)))))
                    for a in field[1:]]
    distances = Counter()
    eligible = Counter()
    survivors = []
    for algebra in algebras:
        remaining = set(invertible)
        while remaining:
            g = min(remaining)
            maps = {mul(g, h) for h in algebra}
            remaining -= maps
            spread = {centers[0], child} | {axis_graphs[m] for m in maps}
            assert len(spread) == q*q+1
            defect = sum(abs(len(spread & s)-size) for s, size in zip(bins, target))
            distances[defect] += 1
            if spread & root == {centers[0]} and len(spread & bins[0]) == 2:
                eligible[defect] += 1
                if not defect:
                    survivors.append(spread)
    total, accepted, minimum = sum(distances.values()), eligible[0], min(distances)
    print(f"q={q}: {total} regular spreads, {sum(eligible.values())} pass parent tests, "
          f"{accepted} pass all. Minimum affine defect {minimum} ({distances[minimum]} spreads).")
    if len(survivors) == 1 and q == 3:
        # Transport the unique admissible regular continuation to all marked children.
        def change_basis(frame, a, b):
            def change(v):
                x, y, z, t = v
                return (x, y, (a[0]*x + a[1]*y + b[0]*z + b[1]*t) % q,
                        (a[2]*x + a[3]*y + b[2]*z + b[3]*t) % q)
            return line(*(change(v) for v in frame))
        domains = []
        for a in field:
            for b in field[1:]:
                m = tuple((x+y) % q for x, y in zip(a, mul(b, conjugation)))
                domains.append((graph(m), m, {change_basis(f, a, b) for f in survivors[0]}))
        failures = Counter()
        for (x, m, s), (y, n, t) in combinations(domains, 2):
            skew = bool(det(tuple((i-j) % q for i, j in zip(m, n))))
            if (x in t) != (y in s):
                failures["reciprocity"] += 1
            elif len(s & t) != (2 if y in s else int(skew)):
                failures["intersection"] += 1
        print(f"q=3: {len(domains)} forced regular stars, pair failures {dict(failures)}")
    if q == 7:
        assert (total, sum(eligible.values()), accepted, minimum) == (882, 113, 0, 32)
    if q == 2:
        binary_completion([infinity]+centers, [root]+stars)


if __name__ == "__main__":
    for field_order in (2, 3, 5, 7):
        analyze(field_order)
