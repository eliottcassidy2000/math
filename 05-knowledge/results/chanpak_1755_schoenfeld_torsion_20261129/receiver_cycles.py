"""Exact rational necessary tests; uses z3-solver. Read unit_receivers.cpp output."""
from collections import Counter
from functools import cache
from itertools import combinations
from math import comb, factorial, gcd, lcm
import sys

import z3
from packing_filter import TARGET, determinant, reduce_pair


@cache
def onto(n, r):
    if n == 0 or r == 0:
        return int(n == r)
    return r * (onto(n-1, r) + onto(n-1, r-1))


@cache
def path_bound(n):
    small = (1, 1, 1, 3, 5, 15, 45, 189, 661, 3357, 15745)
    if n < len(small):
        return small[n]
    return min(comb(n, k) * small[k] * path_bound(n-k) for k in range(1, 11))


@cache
def cover_bound(n, r):
    if r == 0:
        return int(n == 0)
    return sum(comb(n, k) * path_bound(k) * cover_bound(n-k, r-1)
               for k in range(1, n-r+2))


@cache
def packing_bound(n, j):
    if not n or not j:
        return int(n == j)
    # Choose the odd cycle (or singleton) containing the first remaining vertex.
    return sum(comb(n-1, k-1) * (1 if k == 1 else 2*(path_bound(k)//k))
               * packing_bound(n-k, j-1) for k in range(1, n-j+2, 2))


def feasible_relaxation(n, ranks, images, targets):
    solver = z3.SolverFor('QF_LRA')
    mass = [z3.Real(f'a{j}') for j in ranks[:-1]] + [z3.RealVal(1)]
    for a, j in zip(mass[:-1], ranks):
        solver.add(a >= 0, a <= packing_bound(n, j))
    solver.add(mass[-2] <= n*(n*n-1)//12, z3.Sum(mass) <= path_bound(n))
    for k in range(n//2+1):
        # [t^k](1-t)^(n+1) sum_(q>=1) W(q)t^(q-1) counts k descents.
        coeff = [sum((-1)**i * comb(n+1, i) * (k+1-i)**j for i in range(k+1))
                 for j in ranks]
        solver.add(z3.Sum([a*v for a, v in zip(mass, coeff)]) >= 0)
    for i, target in enumerate(targets):
        solver.add(z3.Sum([a*v[i] for a, v in zip(mass, images)]) == target)
    result = solver.check()
    if result == z3.unknown:
        raise RuntimeError(solver.reason_unknown())
    return result == z3.sat


def cycle_residue(points, reduced_target):
    # Determine a_1/2 modulo the order of its column in the quotient lattice.
    first, *rest = points
    index = gcd(*(determinant(a, b) for a, b in combinations(rest, 2)))
    if not index:
        raise ValueError("rank-two lattice required")
    modulus = lcm(*(index // gcd(index, determinant(p, first)) for p in rest))
    answers = [c for c in range(modulus)
               if all((determinant(p, reduced_target) - c*determinant(p, first)) % index == 0
                      for p in rest)]
    if len(answers) != 1:
        raise ValueError("expected a unique residue")
    return modulus, answers[0]


def main():
    stats = Counter()
    forced = Counter()
    surviving_charts = set()
    for line in sys.stdin:
        label, *fields = line.split()
        if label == 'profile':
            values = list(map(int, fields))
            key = values[:4]
            rows = values[4:10], values[10:16]
            images = [tuple(sum(a * onto(j, r) for r, a in enumerate(row, 1)) for row in rows)
                      for j in range(121)]
        elif label == 'survivor':
            *chart, n = map(int, fields)
            assert chart == key
            ranks = list(range(1+(n+1)%2, n+1, 2))
            points = [images[j] for j in ranks[:-1]]
            for sign in (1, -1):
                targets = TARGET-sign, TARGET+sign
                rhs = tuple(t-v for t, v in zip(targets, images[n]))
                reject = reduce_pair(points, rhs)
                if reject:
                    stats[reject] += 1
                    continue
                if any(sum(a*cover_bound(n,r) for r,a in enumerate(row,1)) < t
                       for row,t in zip(rows,targets)):
                    stats['small-block height bound'] += 1
                    continue
                if not feasible_relaxation(n,ranks,points + [images[n]],targets):
                    stats['rational packing inequalities'] += 1
                    continue
                stats['open'] += 1
                surviving_charts.add(tuple(key))
                if n % 2:
                    modulus, residue = cycle_residue(points, tuple(v//2 for v in rhs))
                    if residue:
                        forced[modulus,residue] += 1
                else:
                    modulus, residue = 1, 0
                print('open', *key, n, sign, 'Hamilton cycle residue', residue, 'mod', modulus)
    assert stats['open'] == 51 and len(surviving_charts) == 9 and sum(forced.values()) == 33
    print('outcomes:', dict(stats), 'forced cycle residues (modulus, residue):', dict(forced))


if __name__ == '__main__':
    main()
