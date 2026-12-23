"""Exact controls for the weighted point-degree bound. Standard library only."""
from itertools import combinations
from math import isqrt


def check(ok, context):
    if not ok:
        raise ArithmeticError(context)


def too_many(f, N):
    excess = 5*f-3*N
    return excess > 0 and excess**2 > 2*N*N


def check_line():
    for a in range(101):
        for b in range(101):
            r = max(2, a+b)
            for c in range(a+1):
                check(4*b*(r-2) >= 4*(a+c)*(b-1)-c*(c-1), (a,b,c))
    # The integral endpoint a=c=1 would fail for b=3/2, r=5/2.
    check(3*1 < 2*2, 'fractional control')


def rounding():
    for N in range(2, 100001):
        mmax = (2*N-isqrt(2*N*N)-1)//5
        check(too_many(N-mmax,N) and not too_many(N-mmax-1,N), N)
        for m in (range(1,mmax+1) if N <= 500 else [mmax]):
            t = (12*N-10*m+15)//20
            k = (2*N+2)//5-m
            l = N-m-t
            check(1 <= k <= l and 1 <= t <= l+k, (N,m,l,k,t))
            d4 = 4*(l+k)*(t-m)-2*l*(l+1)-2*k*(k+1)-k*(k-1)-2*t*(t-1)
            check(d4 > 0, (N,m,d4))
    print('line cases and integer rounding passed')


def spaces(n):
    N = n-1
    d = [N]*n
    moves = [(s, sum(1 << (i*n+j) for i,j in combinations(s,2)))
             for r in range(3,n) for s in combinations(range(n),r)]
    count = best = 0

    def visit(start, used):
        nonlocal count, best
        count += 1
        f = len(set(d))
        check(not too_many(f,N), tuple(d))
        best = max(f,best)
        for i in range(start,len(moves)):
            s,mask = moves[i]
            if used & mask:
                continue
            for v in s:
                d[v] -= len(s)-2
            visit(i+1,used|mask)
            for v in s:
                d[v] += len(s)-2

    visit(0,0)
    print(n, 'points,', count, 'labelled spaces, maximum', best)


if __name__ == '__main__':
    check_line()
    rounding()
    for size in range(3,8):
        spaces(size)
