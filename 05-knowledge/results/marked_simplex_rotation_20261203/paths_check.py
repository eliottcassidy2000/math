"""Exact path polynomials and radix recovery; numerical check of the critical constant."""
from fractions import Fraction
from itertools import combinations
from math import comb, log, pi, sqrt


def tournament(n, mask):
    arcs = set()
    for bit, (i, j) in enumerate(combinations(range(n), 2)):
        arcs.add((j, i) if mask >> bit & 1 else (i, j))
    return arcs


def path_census(n, h, arcs):
    """Hamilton-path counts for each subset of the labelled blowup, by endpoint."""
    size = n*h
    incoming = [0]*size
    for i in range(size):
        for j in range(size):
            if (i//h, j//h) in arcs or (i//h == j//h and i < j):
                incoming[j] |= 1 << i
    dp = [[0]*size for _ in range(1 << size)]
    polynomials = [[1]+[0]*size, [0]*(size+1)]
    for mask in range(1, 1 << size):
        used = set()
        for v in range(size):
            if mask >> v & 1:
                used.add(v//h)
                before = mask ^ (1 << v)
                dp[mask][v] = (1 if before == 0 else
                               sum(dp[before][u] for u in range(size)
                                   if before & incoming[v] & (1 << u)))
        count = sum(dp[mask])
        polynomials[0][mask.bit_count()] += count
        if len(used) == n:
            polynomials[1][mask.bit_count()] += count
    return polynomials


def run_weights(h, x):
    """Assigned members of h ordered clones in r ordered nonempty runs."""
    vals = [1]+[0]*h
    for i in range(1, h+1):
        for r in range(i, 0, -1):
            vals[r] = (1+r*x)*vals[r]+r*x*vals[r-1]
    return vals


def skeleton_sum(n, h, arcs, x):
    weights = run_weights(h, x)
    visits = [0]*n
    free = marked = 0

    def extend(last):
        nonlocal free, marked
        value = 1
        for count in visits:
            value *= weights[count]
        free += value
        if all(visits):
            marked += value
        for v in range(n):
            if visits[v] < h and (last is None or (last,v) in arcs):
                visits[v] += 1
                extend(v)
                visits[v] -= 1

    extend(None)
    return free, marked


def finite():
    cases = 0
    for n in range(1, 5):
        for mask in range(1 << comb(n,2)):
            arcs = tournament(n,mask)
            for h in (1,2):
                counts = path_census(n,h,arcs)
                # The h*n+1 distinct evaluations establish equality of the full polynomials.
                for x in range(n*h+1):
                    by_path = tuple(sum(c*x**j for j,c in enumerate(poly)) for poly in counts)
                    assert by_path == skeleton_sum(n,h,arcs,x)
                triangles = sum(all(sum((v,w) in arcs for w in tri)==1 for v in tri)
                                for tri in combinations(range(n),3))
                if n*h >= 3:
                    assert counts[0][3] == comb(n*h,3)+2*h**3*triangles
                cases += 1
    print('Both exact polynomials and cubic corrections passed for', cases,
          'labelled blowups.')


def budget(d,k):
    capacities = [d//j for j in range(1,k+1)]
    assert all(d % j == 0 for j in range(1,k+1))
    coeff = [Fraction(1)]
    for r in capacities:
        factor = Fraction(r+1,r)
        coeff = [a+factor*b for a,b in zip(coeff+[0], [0]+coeff)]
    value = sum(a*(-1)**i for i,a in enumerate(coeff))
    slope = sum(i*a*(-1)**(i-1) for i,a in enumerate(coeff) if i)
    assert -k-slope/value == sum(capacities)
    return sum(2*r+1 for r in capacities), int(-k-slope/value)


def triangle_scaling(h):
    weight = run_weights(h, log(2)/h)
    total = 1.
    for length in range(1,3*h+1):
        r, extra = divmod(length,3)
        term = weight[r]**(3-extra)
        if extra:
            term *= weight[r+1]**extra
        total += 3*term
    return total/sqrt(h)


if __name__ == '__main__':
    finite()
    print('Dimension 420, seven levels: board size and recovered budget', budget(420,7))
    for h in (64,256,1024):
        print('Cyclic triangle at criticality, h =', h, 'normalized count', triangle_scaling(h))
    print('Predicted limiting constant', 3*sqrt(6*pi)/(4*log(2)))
