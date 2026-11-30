"""Mixed Hamilton-path coefficients on nested arc cubes, with a separate gap count."""

from collections import defaultdict
from itertools import combinations, permutations
from math import comb, prod
from functools import lru_cache

from WILD import check, hcount, read


def arcs_for(tiles):
    return tuple((a-1,b+1) for a,b in tiles)


def subsets(arcs):
    for size in range(len(arcs)+1):
        yield from combinations(arcs, size)


def coefficient(arcs):
    """Evaluate the positive central-difference polynomial at one."""
    if not arcs:
        return 1
    arcs = sorted(arcs)
    weights = [inner_left-left+right-inner_right-1
               for (left,right),(inner_left,inner_right) in zip(arcs,arcs[1:])]
    weights.append(arcs[-1][1]-arcs[-1][0]-1)
    check(all(w >= 1 for w in weights))
    poly = {0:1}
    for w in reversed(weights):
        new = defaultdict(int)
        for deg,val in poly.items():
            n = deg+w
            for j in range(1,n+1,2):
                new[n-j] += 2*val*comb(n,j)
        poly = new
    return sum(poly.values())


def forest_coefficient(n, arcs):
    """Multiply slot polynomials in the containment forest; wrap each parent."""
    left_to_right = dict(arcs)

    def interval(start, stop):
        result = {0:1}
        while start < stop:
            right = left_to_right.get(start)
            if right is None:
                factor = {1:1}
                start += 1
            else:
                factor = defaultdict(int)
                for degree, value in interval(start+1,right).items():
                    for j in range(1,degree+1,2):
                        factor[degree-j+1] += 2*comb(degree,j)*value
                start = right+1
            result_new = defaultdict(int)
            for x,a in result.items():
                for y,b in factor.items():
                    result_new[x+y] += a*b
            result = result_new
        return result

    return sum(interval(0,n).values())


def endpoint_orders(n, arcs):
    """Literal Hamilton counts via endpoint orders and nonempty ascending gaps."""
    endpoints = {v for edge in arcs for v in edge}
    free = set(range(n))-endpoints
    total = 0
    for perm in permutations(sorted(endpoints)):
        extended = (-1,)+perm+(n,)
        steps = list(zip(extended,extended[1:]))
        if any(x>y and (y,x) not in arcs for x,y in steps):
            continue
        must_fill = [i for i,pair in enumerate(steps) if pair in arcs]
        choices = [[i for i,(a,b) in enumerate(steps) if a < z < b] for z in free]
        for empty in subsets(must_fill):
            total += (-1)**len(empty)*prod(sum(i not in empty for i in row) for row in choices)
    return total


def cube(n, arcs):
    heights = []
    for mask in range(1 << len(arcs)):
        chosen = tuple(edge for i,edge in enumerate(arcs) if mask >> i & 1)
        val = sum(coefficient(sub) for sub in subsets(chosen))
        check(val == endpoint_orders(n, chosen))
        heights.append(val)
    return heights


def main():
    for n in range(3,10):
        for k in range(1,(n-1)//2+1):
            for endpoints in combinations(range(n),2*k):
                arcs = tuple(zip(endpoints[:k], reversed(endpoints[k:])))
                if arcs[-1][1]-arcs[-1][0] < 2:
                    continue
                delta = sum((-1)**(k-len(sub))*hcount(n,sub) for sub in subsets(arcs))
                check(delta == coefficient(arcs))
    for n in range(3,10):
        arcs = [(a,b) for a in range(n) for b in range(a+2,n)]
        literal = lru_cache(None)(lambda sub: hcount(n,sub))
        for k in range(1,(n-1)//2+1):
            for chosen in combinations(arcs,k):
                if len({v for edge in chosen for v in edge}) != 2*k:
                    continue
                if any(a<c<b<d for (a,b),(c,d) in combinations(chosen,2)):
                    continue
                mixed = sum((-1)**(k-len(sub))*literal(sub) for sub in subsets(chosen))
                check(mixed == forest_coefficient(n,chosen) and mixed >= 2**k)
    check(hcount(4,((0,2),(1,3))) == 5)
    first, center = None, None
    for q in range(3,106,2):
        m = q//2
        groups = defaultdict(list)
        for a in range(1,m+1):
            for b in range(a,m+1):
                groups[read(q,a,b)].append((a,b))
        if first is None and any(len(g)>=3 for g in groups.values()):
            first = q
        if center is None and any(x==y and len(g)>=3 for (x,y),g in groups.items()):
            center = q
        if q in (49,75,81,105):
            print(q,"largest fibre",max(map(len,groups.values())))
        if q in (75,105):
            for (x,y),tiles in groups.items():
                if len(tiles) != 3 or (q==105 and x!=y):
                    continue
                arcs = arcs_for(tiles)
                print(q,tiles,"mixed",coefficient(arcs),"cube",cube(m+2,arcs))
    check(first == 75 and center == 105)
    print("First triple fibre 75; first mirror-fixed triple fibre 105.")


if __name__ == "__main__":
    main()
