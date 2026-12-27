"""Four addresses, unshortened ghost dynamics, square sums, two moments."""
from fractions import Fraction as Q
from math import isqrt


def address(pair):
    a, b = pair
    return next(d for d in (a+1, b+1) if d & (d-1) == 0)


def swap(a, b):
    return lambda x: {a:b, b:a}.get(x,x)


def ghost(n):
    orbit = []
    while n not in orbit:
        assert len(orbit) < 2000
        orbit.append(n)
        n = n//2 if n%2 == 0 else 3*n-1
    m = orbit.index(n)
    return m, len(orbit)-m, n, min(orbit[m:]), max(orbit)


def path(N):
    nbr = {a:[b for b in range(1,N+1) if a!=b and isqrt(a+b)**2 == a+b]
           for a in range(1,N+1)}

    def extend(seq):
        if len(seq)==N:
            return seq
        for b in nbr[seq[-1]]:
            if b not in seq:
                val = extend(seq+[b])
                if val:
                    return val
    return next(seq for a in range(1,N+1) if (seq:=extend([a])))


def log_over_n(n):
    # log n = 2 atanh((n-1)/(n+1)), positive tail
    t = Q(n-1,n+1)
    m = 16
    low = 2*sum(t**k/k for k in range(1,2*m,2))/n
    return low,low+2*t**(2*m+1)/((2*m+1)*(1-t*t)*n)


if __name__ == "__main__":
    digits = [2,4,6,8]
    S = swap(address((1,5)),address((2,3)))
    T = swap(address((2,7)),address((3,5)))
    rho = {x:T(S(x)) for x in digits}
    assert rho == {2:8,4:2,6:6,8:4}
    assert all(S(T(S(x))) == pow(x,-1,5) + (5 if pow(x,-1,5)%2 else 0)
               for x in digits)
    assert all(rho[x]==(x if x==6 else 9*x%10 if x==2 else 3*x%10) for x in digits)
    print('rotation',rho,'reflection',{x:S(T(S(x))) for x in digits})
    assert 641*6700417==2**32+1
    for j in range(6):
        n = 2**(2**j)+1
        a = pow(3,(n-1)//2,n)
        assert (a==n-1) == (1<=j<=4)
        print(j,n,'half power',a,'ghost tail period entry min peak',*ghost(n))
    assert pow(3,2**31,641)==357
    print('Hamiltonian paths')
    for n in (15,23):
        p = path(n)
        assert sorted(p)==list(range(1,n+1)) and all(isqrt(x+y)**2==x+y for x,y in zip(p,p[1:]))
        print(n,*p)
    for j in (2,4):
        partial = sum((-1)**n*log_over_n(n)[n%2]**j for n in range(2,6))
        assert partial>Q(1,10000)
        print('moment',j,'partial through 5 > 1/10000')
