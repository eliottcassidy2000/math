"""The physical phase-report kernels on the five ranks and the six-clock rectangle."""
from itertools import combinations, product
from math import gcd


def kernel(periods, edges):
    # All periods divide the last, so fixing its phase to zero gauges out common time.
    legal = []
    for initial in product(*(range(p) for p in periods[:-1])):
        x = initial+(0,)
        if all((x[i]-x[j]) % gcd(periods[i],periods[j]) == 0 for i,j in edges):
            legal.append(x)
    return legal


def main():
    p = (2,3,6,18,36)
    edges = list(combinations(range(5),2))
    expected = [(0,0,0,6*k,0) for k in range(3)]
    assert kernel(p,[e for e in edges if e != (3,4)]) == expected
    assert len(kernel(p,edges)) == 1
    q = (2,3,12,6,18,36)
    cross = list(product(range(3),range(3,6)))
    assert kernel(q,cross) == [(0,0,0,0,6*k,0) for k in range(3)]
    assert len(kernel(q,cross+[(4,5)])) == 1
    labels = [k for k in product(*(range(1,r) for r in p))
              if sum(a*(36//r) for a,r in zip(k,p)) % 36 == 0]
    assert len(labels) == 162
    assert sum(k[3]%3 == 0 for k in labels) == 42
    assert sum(len(kernel(p,subset))==1 for subset in combinations(edges,4)) == 18
    print('full-support modes 162, rectangle-visible 42, minimum trees 18')
    for b in range(1,8):
        c = (b+1)//2
        reports = [(3,4)]*b+[(2,3)]*c
        for i in (0,1):
            reports += [(i,2)]*(b//2)+[(i,4)]*c
        distance = min(sum((x[i]-x[j])%gcd(p[i],p[j]) != 0 for i,j in reports)
                       for x in (s+(0,) for s in product(*(range(r) for r in p[:-1]))) if any(x))
        assert distance==b and len(reports)==3*b+c
    print('explicit distance certificates checked through seven')


if __name__ == '__main__':
    main()
