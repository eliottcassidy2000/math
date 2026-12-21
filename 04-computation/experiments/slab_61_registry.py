"""Exact projection geometry. Costs are computed in units of 1/3."""
from collections import Counter
from functools import lru_cache
from itertools import product, permutations


def require(ok):
    if not ok:
        raise ArithmeticError("slab projection control")


def project(x):
    return tuple(v-min(x) for v in x)


def cost3(x, y):
    u = [i-j for i, j in zip(x, y)]
    return 3*sum(i*i for i in u)-sum(u)**2


def test_cubes():
    for r in range(1, 10):
        cube = list(product(range(2*r+1), repeat=3))
        P = set(map(project, cube))
        F = [x for x in cube if sum(x) % 2 == 0]
        V = set(map(project, F))
        require(len(P) == 12*r*r+6*r+1 and len(V) == 12*r*r+1)
        require(len(F)-2-len(P) == (r-2)*(4*r*r+2*r+1))
        require(P-V == {p for i in range(1, 2*r, 2)
                        for p in permutations([0, i, 2*r])})
    cube = list(product(range(5), repeat=3))
    slab = {project(x) for x in cube if sum(x) in (4, 6, 8)}
    caps = sorted(project(x) for x in cube if sum(x) in (2, 10))
    holes = sorted(set(map(project, cube))-slab)
    require(len(slab) == 49 and len(caps) == len(set(caps)) == len(holes) == 12)
    require(set(caps) <= slab)
    print("full footprint, slab, overlaps, holes", 61, len(slab), len(caps), len(holes))
    return caps, holes


def best(X, Y):
    n = len(X)

    @lru_cache(None)
    def rec(mask):
        if not mask:
            return {0: (0, 1)}
        i = mask.bit_count()-1
        row = {}
        for j, y in enumerate(Y):
            if mask >> j & 1:
                wrong = int((sum(X[i])-sum(y)) % 3 != 0)
                c = cost3(X[i], y)
                for w, (value, ways) in rec(mask ^ (1 << j)).items():
                    v, u = w+wrong, value+c
                    old, count = row.get(v, (10**6, 0))
                    if u <= old:
                        row[v] = (u, ways+(count if old == u else 0))
        return row
    return rec((1 << n)-1)


def symmetries(X, Y):
    def image(x, s, p):
        return project(tuple(s*x[j] for j in p))

    def fixed(assign, s, p):
        return all(assign[image(x, s, p)] == image(y, s, p) for x, y in assign.items())

    options = []
    for x in X:
        costs = {y: cost3(x, y) for y in Y if (sum(x)-sum(y)) % 3 == 0}
        options.append([y for y in costs if costs[y] == min(costs.values())])
    require(all(len(a) == 2 for a in options))
    types = Counter()
    for assignment in product(*options):
        if len(set(assignment)) != len(assignment):
            continue
        match = dict(zip(X, assignment))
        group = [(s, p) for s in (1, -1) for p in permutations(range(3)) if fixed(match, s, p)]
        require(len(group) == 6 and (1, (1, 2, 0)) in group)
        types["C6" if (-1, (0, 1, 2)) in group else "S3"] += 1
    require(types == {"C6": 2, "S3": 2})
    print("optimal registry-preserving assignments by stabilizer", dict(sorted(types.items())))


if __name__ == "__main__":
    X, Y = test_cubes()
    result = best(X, Y)
    print("errors, triple cost, minimizers")
    for errors, (v, count) in sorted(result.items()):
        print(errors, v, count)
    require([result[e] for e in (0, 2, 4, 6)] == [(144, 4), (136, 36), (128, 96), (120, 64)])
    require(min(v for e, (v, count) in result.items() if e > 6) > 120)
    symmetries(X, Y)
