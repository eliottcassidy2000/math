"""Exact finite checks of the coordinates. Run with python3 -B."""
from collections import Counter
from itertools import combinations, product
from math import gcd, comb


def cycles(p):
    seen = set()
    counts = Counter()
    for i in range(len(p)):
        if i in seen:
            continue
        k, j = 0, i
        while j not in seen:
            seen.add(j)
            j = p[j]
            k += 1
        assert j == i
        counts[k] += 1
    return tuple(sorted(counts.items()))


def partitions(n, minimum=1):
    if not n:
        yield ()
    for i in range(minimum, n+1):
        for tail in partitions(n-i, i):
            yield (i,) + tail


def pair_types():
    pairs = list(combinations(range(11), 2))
    kinds = set()
    for parts in partitions(11):
        p = []
        for k in parts:
            i = len(p)
            p.extend(list(range(i+1,i+k)) + [i])
        kinds.add(cycles([pairs.index(tuple(sorted((p[x],p[y])))) for x,y in pairs]))
    return kinds


def defect(n):
    a = sum(j**3//n for j in range(1,n))
    c = sum(i*j//n for i,j in product(range(1,n), repeat=2))
    b = sum((n-1)*(n-2)+1-(j**3+n-1)//n for j in range(1,n))
    assert 4*c-a-b == sum(2*(gcd(j,n)-1)-int(j**3%n==0) for j in range(1,n))
    return a,c,b,4*c-a-b


def pair(z):
    s = pow(9,z%5,11)
    return frozenset(((z-s)%11,(z+s)%11))


def main():
    assert [n for n in range(3,126,2) if defect(n)[3] == 32] == [15]
    assert [defect(n)[3] for n in [9,25,27,49,125]] == [6,28,48,66,328]
    print('A,C,B,defect', {n:defect(n) for n in [15,17,23]})
    for n, ratios in [(17,(9,8,23)),(23,(12,11,32))]:
        assert tuple(r*comb(n-1,2) for r in ratios)==defect(n)[:3]
    assert [a for a in range(55) if (a*a-a-1)%55==0]==[8,48]
    kinds = pair_types()
    for a in [8,48]:
        for k in range(1,21):
            p = [pow(a,k,55)*z%55 for z in range(55)]
            assert (cycles(p) in kinds) == (k==20)
        print('multiplier',a,'slot cycles',cycles([a*z%55 for z in range(55)]))
    points = [pair(z) for z in range(55)]
    assert len(set(points)) == 55
    # For this labeling test the full intersection by all 2,200 affine maps.
    stars = {frozenset(z for z in range(55) if x in points[z]) for x in range(11)}
    common = set()
    for a in range(55):
        if gcd(a,55)>1:
            continue
        for b in range(55):
            if all(frozenset((a*i+b)%55 for i in X) in stars for X in stars):
                common.add((a,b))
    assert len(common)==110
    for c in range(1,11):
        for d in range(11):
            image = [points.index(frozenset((c*x+d)%11 for x in P)) for P in points]
            assert ((image[1]-image[0])%55,image[0]) in common
            if d==0 and c in (4,8):
                a = 48 if c==4 else 8
                assert sum(image[z]!=a*z%55 for z in range(55))==44
    print('common actions', len(common), 'changed positions 44 for each corrected root')


if __name__ == '__main__':
    main()
