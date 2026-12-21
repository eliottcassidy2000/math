"""Slab coordinates, SCC deletion multiplicities, and registry losses."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product, permutations
from math import isqrt, prod


def require(ok):
    if not ok:
        raise ArithmeticError("sandwich controls")


def tournament(d, j):
    blocks = [(a,) for a in range(d)]
    blocks.insert(j, (d, d+1, d+2))
    edges = {(d, d+1), (d+1, d+2), (d+2, d)}
    for B, C in combinations(blocks, 2):
        edges.update(product(B, C))
    return edges


def read(V, arcs):
    degree = {x: sum((x, y) in arcs for y in V) for x in V}
    cyclic = [tri for tri in combinations(V, 3)
              if all(sum((x, y) in arcs for y in tri) == 1 for x in tri)]
    if not cyclic:
        return None
    require(len(cyclic) == 1)
    scores = {degree[x] for x in cyclic[0]}
    require(len(scores) == 1)
    return 5+len(V)-1-2*scores.pop()


def deletion():
    for d in range(1, 13):
        V = set(range(d+3))
        for j in range(d+1):
            E = tournament(d, j)
            label = 5+2*j-d
            require(read(V, E) == label)
            require(read(V, {(y, x) for x, y in E}) == 10-label)
            require(Counter(read(V-{x}, E) for x in V)
                    == Counter({None: 3, label-1: j, label+1: d-j}))
    weights = Counter()
    for bits in product([0, 1], repeat=4):
        for i in range(4):
            weights[2+2*(sum(bits)-bits[i])] += 1
    require([weights[m] for m in (2, 4, 6, 8)] == [8, 24, 24, 8])
    stencil = [(-1)**j*weights[2+2*j]//8 for j in range(4)]
    v = prod(Fraction(m*m-1)**w for m, w in zip((2, 4, 6, 8), stencil))
    require(v == Fraction(49, 81))
    print("deletion N=4..15, four-bit stencil", stencil, v)


def slots():
    values = []
    for a in range(2, 501, 2):
        for b in range(a+2, 501, 2):
            c, rem = divmod(b*b, a)
            if not rem and not c % 2 and min(b-a, c-b) == 2:
                values.append((a, b, c))
    require(values == [(2, 4, 8)])
    print("GP up to middle 500", values)
    even = Counter(sum(t) for t in product(range(5), repeat=3) if sum(t) % 2 == 0)
    require([even[k] for k in range(2, 11, 2)] == [6, 15, 19, 15, 6])
    print("interior FCC", sorted((k, even[k]) for k in range(2, 11, 2)))
    for r in range(1, 101):
        prime = lambda x: x >= 2 and all(x % t for t in range(2, isqrt(x)+1))
        require(all((2*abs(i-r) <= r) == prime(2*i+1) for i in range(2*r+1))
                == (r == 2))
    marked = Counter()
    for p in permutations(range(1, 10)):
        f = lambda i: p[i-1]
        if not all(f(10-x) == 10-f(x) for x in range(1, 10)):
            continue
        if all(abs(f(i+1)-f(i)) == 1 for i in range(1, 9)):
            marked["path"] += 1
            marked["dyadic"] += {f(i) for i in (2, 4, 8)} == {2, 4, 8}
    require(marked == {"path": 2, "dyadic": 1})
    print("path", marked["path"], "with dyadic marks", marked["dyadic"])
    states = Counter()
    flank = (1, 3, 7, 9)
    for p in permutations(flank):
        f = dict(zip(flank, p))
        if all(f[10-x] == 10-f[x] for x in flank):
            shell = f[3] in (3, 7)
            reg = (f[1]-f[7]) % 3 == 0
            states.update(dict(duality=1, shell=shell, registry=reg, both=reg and shell))
    require(states == dict(duality=8, shell=4, registry=4, both=2))
    print("flank groups", dict(states))


def retractions():
    for r in (1, 2, 3):
        T = range(-2*r, 2*r+1)
        odds = list(T)[1::2]
        costs = {}
        options = [[v for v in range(-r, r+1) if abs(t-v) <= r] for t in odds]
        for vals in product(*options):
            y = dict(zip(odds, vals))
            y.update({t: t//2 for t in T if t % 2 == 0})
            losses = sum((2*y[t]-t) % 3 != 0 for t in T)
            inv = sum(y[u] > y[v] for u, v in combinations(T, 2))
            costs[losses] = min(costs.get(losses, inv), inv)
        require(costs == {k: 2*r-k for k in range(2, 2*r+1)})
        print("r", r, "loss -> min inversions", costs)


if __name__ == "__main__":
    slots()
    deletion()
    retractions()
