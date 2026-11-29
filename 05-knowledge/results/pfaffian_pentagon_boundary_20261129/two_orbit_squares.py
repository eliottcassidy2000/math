"""Square counts in two-layer graphs invariant under simultaneous translation."""
from itertools import combinations
from math import comb


def profile(m, left, right):
    return [sum((a-x) % m in right for a in left) for x in range(m)]


def square_profiles(m, a, b, k):
    """A, B are the internal symmetric step sets; K gives first-to-second steps."""
    u, v, c = (profile(m, s, s) for s in (a, b, k))
    z = profile(m, a, b)
    numerators = [
        sum(comb(n, 2) for n in u[1:]), sum(comb(n, 2) for n in v[1:]),
        2*sum(comb(n, 2) for n in c[1:]),
        2*sum(c[x]*u[x] for x in range(1, m)),
        2*sum(c[x]*v[x] for x in range(1, m)),
        2*sum(cx*zx for cx, zx in zip(c, z)),
    ]
    assert all((m*n) % 4 == 0 for n in numerators)
    triangle_free = not (any(u[x] for x in a) or any(v[x] for x in b)
                         or any(c[x] for x in a | b))
    return tuple(m*n//4 for n in numerators), triangle_free


def brute_counts(m, a, b, k):
    neighbors = [{(i+g) % m for g in a} | {m+(i+d) % m for d in k} for i in range(m)]
    neighbors += [{m+(i+g) % m for g in b} | {(i-d) % m for d in k} for i in range(m)]
    counts = [0]*6
    for p, q in combinations(range(2*m), 2):
        for r, s in combinations(neighbors[p] & neighbors[q], 2):
            levels = [v >= m for v in (p,r,q,s)]
            n = sum(levels)
            if n == 2:
                bucket = 2 if levels[0] == levels[2] else 5
            else:
                bucket = {0: 0, 1: 3, 3: 4, 4: 1}[n]
            counts[bucket] += 1
    triangle_free = all(not (neighbors[p] & neighbors[q])
                        for p in range(2*m) for q in neighbors[p])
    return tuple(n//2 for n in counts), triangle_free


def bound(m, a, b, k, triangle_free):
    base = [s*(s-2)//8 for s in (a, b)]
    demand = [(s*(s-1)+k*(k-1)-(m-1)+(s if triangle_free else 0))//2
              for s in (a, b)]
    # In square orbits, the two inequalities are 2I_i+C+H_i >= demand_i.
    # Beyond their baselines, each additional orbit pays at most two units
    # toward one demand or at most one unit toward each demand.
    excess = [max(0, d-2*i) for d,i in zip(demand, base)]
    return m*(sum(base)+(sum(excess)+1)//2)


def minima(m, mean, triangle_free, regular):
    bounds = []
    for k in range(mean+1):
        first = 2*(mean-k)
        for a in range(0, first//2+1, 2):
            b = first-a
            if not regular or a == b:
                bounds.append((bound(m, a, b, k, triangle_free), a, b, k))
    best = min(row[0] for row in bounds)
    return [r for r in bounds if r[0] == best]


if __name__ == '__main__':
    m = 5
    symmetric_sets = [set(), {1, 4}, {2, 3}, {1, 2, 3, 4}]
    for a in symmetric_sets:
        for b in symmetric_sets:
            for bits in range(1 << m):
                k = {i for i in range(m) if bits >> i & 1}
                assert square_profiles(m, a, b, k) == brute_counts(m, a, b, k)
    print('All 512 two-layer graphs on two cyclic 5-sets checked by square type.')
    print('Lower bounds (squares, first degree, second degree, cross degree):')
    for triangle_free in (False, True):
        for regular in (False, True):
            print('Triangle-free required',triangle_free,'regular required',regular,
                  minima(1625, 57, triangle_free, regular))
