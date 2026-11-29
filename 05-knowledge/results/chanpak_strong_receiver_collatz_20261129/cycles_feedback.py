"""Exact rational separation for receivers with three or four feedback vertices.

The standard library checks boxes and rational inequalities. SciPy chooses candidate
dual coefficients for the cases which need them. No floating decision is accepted.
"""
from collections import Counter
from fractions import Fraction
from functools import cache
from math import comb, factorial, prod

from cycles_components import TARGET, cases, images


def choose(n, k):
    return comb(n,k) if 0 <= k <= n else 0


def mixed_subsets(n, k):
    return choose(n,k)-choose(n//2,k)-choose(n-n//2,k)


def assignments(kind, total):
    if not kind:
        if total == 0:
            yield ()
        return
    t = kind[0]
    for u in range(max(0,3-t),total+1):
        if (u+t)%2:
            for rest in assignments(kind[1:],total-u):
                yield (u,)+rest


def kinds(f):
    triples = ((1,), (1,1), (2,), (1,1,1), (1,2), (3,))
    if f == 3:
        return triples
    if f == 4:
        return triples + ((1,1,1,1), (1,1,2), (2,2), (1,3), (4,))
    raise ValueError(f)


@cache
def packing_cap(n, kind, j, f):
    m = n-f
    t = sum(kind)
    b = len(kind)
    u = j-t+b
    if not 0 <= u <= m:
        return 0
    per_type = (comb(f,t)*factorial(t)*2**b //
                (prod(kind)*prod(factorial(k) for k in Counter(kind).values())))
    cap = 0
    for sizes in assignments(kind,u):
        ways, remaining = 1, m
        for gaps,used in zip(kind,sizes):
            if gaps == 1:
                ways *= mixed_subsets(remaining,used)
            else:
                ways *= comb(remaining,used)*gaps**used
            remaining -= used
        cap += per_type*ways
    return cap


def even_choices(sizes, half):
    """Choose 2*half elements, taking an even number from each group."""
    counts = [1]+[0]*half
    for size in sizes:
        counts = [sum(counts[i-d]*choose(size,2*d) for d in range(i+1))
                  for i in range(half+1)]
    return counts[half]


def insertion_choices(kind, half):
    """Assign 2*half labeled sites to gaps, with even totals on each cycle."""
    counts = [1]+[0]*half
    for gaps in kind:
        counts = [sum(counts[i-d]*comb(2*i,2*d)*gaps**(2*d) for d in range(i+1))
                  for i in range(half+1)]
    return counts[half]


@cache
def shadow(n, kind, j, half, f):
    m = n-f
    u = j-sum(kind)+len(kind)
    options = assignments(kind,u)
    deletion = min(even_choices([max(0,s-2*t) for s,t in zip(sizes,kind)],half)
                   for sizes in options)
    insertion = comb(m-u+2*half,2*half)*insertion_choices(kind,half)
    return deletion,insertion


def box_excludes(values, caps, target):
    for normal in [(1,0),(0,1)]+[(b,-a) for a,b in values]:
        widths = [(normal[0]*a+normal[1]*b)*c for (a,b),c in zip(values,caps)]
        y = normal[0]*target[0]+normal[1]*target[1]
        if not sum(min(0,w) for w in widths) <= y <= sum(max(0,w) for w in widths):
            return True
    return False


def binomial_rows(n,f):
    rows = set()
    for active in range(4):
        for singleton in range(4-active):
            protected = 2*active+singleton
            for N in range(n-f-protected+1):
                row = tuple(choose(N,k)*active**max(0,k)
                            for k in (j-2-protected for j in range(2,n,2)))
                if any(row):
                    rows.add(row)
    return sorted(rows)


def equations(n, vectors, target, depth, kernels, f):
    # The first equality imposes the ray through the target. Height is maximized on it.
    ptr, cap, obj, ray = [], [], [], []
    links = []
    ht = target[0]
    delta = target[1]-ht
    for kind in kinds(f):
        indices = {}
        for j in range(2,n,2):
            b = packing_cap(n,kind,j,f)
            if not b:
                continue
            found = indices[j] = len(ptr)
            ptr.append((kind,j))
            x,y = vectors[(j-2)//2]
            limit = min(Fraction(b),Fraction(ht,x))
            cap.append(limit)
            obj.append(limit*x/ht)
            ray.append(1000*limit*((y-x)*ht-x*delta)/(ht*ht))
            for half in range(1,depth+1):
                previous = indices.get(j-2*half)
                if previous is None:
                    continue
                D,I = shadow(n,kind,j,half,f)
                if D:
                    scale = max(D*limit,I*cap[previous])
                    links.append({found:D*limit/scale,previous:-I*cap[previous]/scale})
    eq = [{i:v for i,v in enumerate(ray) if v}]
    if kernels:
        triple = [(i,j) for i,(kind,j) in enumerate(ptr) if kind==(3,)]
        coefficients = [{i:Fraction(1)} for i,_ in triple]
        for row in binomial_rows(n,f):
            scale = min(cap[i]/row[(j-2)//2] for i,j in triple if row[(j-2)//2])
            k = len(obj)
            obj.append(Fraction(0))
            for (i,j),relation in zip(triple,coefficients):
                if row[(j-2)//2]:
                    relation[k] = -scale*row[(j-2)//2]/cap[i]
        eq.extend(coefficients)
    return obj,eq,links


def dual_bound(obj, equations, inequalities):
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import lil_matrix

    n = len(obj)

    def matrix(rows):
        output = lil_matrix((len(rows),n))
        for i,row in enumerate(rows):
            for k,c in row.items():
                output[i,k] = float(c)
        return output.tocsr()

    result = linprog([-float(x) for x in obj],A_eq=matrix(equations),
                     b_eq=np.zeros(len(equations)),A_ub=matrix(inequalities),
                     b_ub=np.zeros(len(inequalities)),bounds=(0,1),method="highs")
    if not result.success:
        return None
    # Convert suggested multipliers to rationals; orient interval multipliers correctly.
    limit = 10**12
    residual = obj.copy()
    for rows,multipliers,positive in [(equations,result.eqlin.marginals,False),
                                      (inequalities,result.ineqlin.marginals,True)]:
        for row,y in zip(rows,multipliers):
            v = Fraction(round(-y*limit),limit)
            if positive:
                v = max(0,v)
            for k,c in row.items():
                residual[k] -= v*c
    return sum(max(0,r) for r in residual)


def run(f):
    counts = Counter()
    for key,n,sign,_,_,rows in cases():
        raw = images(n,rows)
        target = tuple(t-x for t,x in zip((TARGET-sign,TARGET+sign),raw[n]))
        js = list(range(2,n,2))
        vectors = [raw[n-j] for j in js]
        caps = [sum(packing_cap(n,k,j,f) for k in kinds(f)) for j in js]
        if box_excludes(vectors,caps,target):
            counts["box"] += 1
            continue
        for depth,kernels,label in [(1,False,"two-site deletion"),
                                    (2,False,"four-site deletion"),
                                    (2,True,"binomial rows")]:
            bound = dual_bound(*equations(n,vectors,target,depth,kernels,f))
            if bound is not None and bound < 1:
                counts[label] += 1
                if depth == 2:
                    print(key,n,sign,label,"height fraction below",
                          (1000000*bound.numerator//bound.denominator+1),"/ 1000000")
                break
        else:
            counts["unresolved"] += 1
            print("unresolved",f,key,n,sign)
    print("feedback bound",f,dict(counts))
    assert sum(counts.values())==51 and counts["unresolved"] == {3:0,4:17}[f]


if __name__ == "__main__":
    run(3)
    run(4)
