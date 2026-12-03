"""Construct six octahedral indices for a one-step anchor change."""
from math import isqrt

HARD = (17, 35, 55, 61, 73, 79, 80, 200, 206, 213, 225, 309)


def octa(x):
    return (2*x**3+x)//3


def triangular(x):
    return x*(x+1)//2


def residual(a, e):
    return 2*a*(a-1)+1+e


def baseline(p, j):
    m = (p-1)//2
    return j*(octa(m)+octa(m+1))+(3-j)*2*octa(p)


def first_anchor(threshold, e):
    """Least a >= 1 with residual(a,e) >= threshold."""
    if threshold <= e+1:
        return 1
    a = (1+isqrt(2*(threshold-e)-1))//2
    return a+(residual(a, e)<threshold)


def indices_for(p, j, r):
    functions = [triangular]*j + [lambda t: t*t]*(3-j)
    vals = []
    for i, f in enumerate(functions):
        limit = (p-1)//2 if i < j else p
        vals.append({f(t): t for t in range(limit+1) if f(t) <= r})
    for x, u in vals[0].items():
        for y, v in vals[1].items():
            if y > r-x:
                break
            w = vals[2].get(r-x-y)
            if w is None:
                continue
            six = []
            for i, offset in enumerate((u,v,w)):
                if i < j:
                    m = (p-1)//2
                    six.extend((m-offset,m+1+offset))
                else:
                    six.extend((p-offset,p+offset))
            return six
    raise AssertionError('Missing quadratic representation')


def example(e, primes):
    j = (1-e)%4
    for p in primes:
        if p%4 != 1 or pow(-2*e-1,(p-1)//2,p) != 1:
            continue
        base = baseline(p,j)
        start = first_anchor(base+(p**3+31)//32,e)
        end = first_anchor(base+p**3//16+1,e)
        for a in range(start,end):
            target = residual(a,e)
            r, rem = divmod(target-base,4*p)
            if rem or (j == 0 and r%8 != 1):
                continue
            six = indices_for(p,j,r)
            assert min(six)>0 and max(six)<a-1
            assert sum(octa(t) for t in six) == target
            assert octa(a)+e == octa(a-1)+sum(octa(t) for t in six)
            return p,a,j,r,six
    raise AssertionError('Example search range exhausted')


def main():
    cap = 2500
    primes = [p for p in range(5,cap) if all(p%d for d in range(2,isqrt(p)+1))]
    costs = [0]
    coins = [octa(n) for n in range(1,10) if octa(n)<=max(HARD)]
    for n in range(1,max(HARD)+1):
        costs.append(1+min(costs[n-c] for c in coins if c<=n))
    assert tuple(n for n,c in enumerate(costs) if c==7) == HARD
    assert {triangular(t)%8 for t in range(16)} == set(range(8))
    print('residual, prime, anchor, number of odd pairs, quotient, six replacement indices')
    for e in HARD:
        print(e,*example(e,primes))


if __name__ == '__main__':
    main()
