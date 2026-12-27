"""Independent exact checks for torus-fruit-collatz.md. Uses only Python's standard library."""
from fractions import Fraction
from math import gcd, isqrt


def check(ok):
    if not ok:
        raise ArithmeticError("fruit / signed table check failed")


def floor_pairs(n):
    # Independent inverse cubic sum, recording columns as the root changes.
    bound = (n-1)*(n-2)
    first = [0] * n
    x = 0
    for y in range(1, bound+1):
        while (x+1)**3 <= n*y:
            x += 1
            first[x] = y
    for j in range(1, n//2+1):
        a = sum(i**3//n for i in (j,n-j))
        b = sum(i*j//n+i*(n-j)//n for i in range(1,n))
        z = 0
        for i in (j,n-j):
            if first[i]:
                z += bound-first[i]+1
        yield a,b,z


def fruit():
    count = 0
    positive = 0
    scores = 0
    for n in range(3,1202,2):
        N = n-2
        T = N*(N+1)//2
        pairs = list(floor_pairs(n)) if n<=151 else None
        for j in range(1,n//2+1):
            count += 1
            k = j-1
            U = 2*T+int(j**3 % n==0)
            Y = T+gcd(j,n)-1
            d = 3*k*(N-k)
            x,y,z = U-d,Y,U+d
            if pairs is not None:
                check((x,y,z)==pairs[k])
            a,b,c = y+z-x,x+z-y,x+y-z  # twice the three contact lengths
            check((min(a,b,c)>0)==(2*d<Y))
            check((a%2==b%2==c%2==0)==(Y%2==0))
            score = Fraction(a,b+c)+Fraction(b,a+c)+Fraction(c,a+b)
            e = 2*Y-U
            check(score-2==Fraction((9*Y-2*U)*d*d-U*e*(2*U-Y),2*Y*x*z))
            check((score==2)==(j==1))
            if min(a,b,c)<=0:
                continue
            positive += 1
            check(2<=score<Fraction(13,6))
            check((score.denominator==1)==(j==1))
            scores += int(score.denominator==1)
            if not k:
                check((a,b,c)==(T,3*T,T))
    print("Odd n 3..1201, direct floors through 151. Pairs, positive, integral scores:",
          count,positive,scores)


def C(x,eps):
    return x//2 if x%2==0 else 3*x+eps


def step(u,n):
    # Unit code i^u, n>0. Magnitude sign is (-1)^u.
    return n//2 if n%2==0 else 3*n+(-1)**u


def table():
    for n in range(1,4097):
        for u in range(4):
            x = n if u<2 else -n
            eps = (1 if x>0 else -1)*(-1)**u
            v = step(u,n)
            check(C(x,eps)==(v if x>0 else -v))
            check(step(u+2,n)==v)
            check(step(u+1,n)-v==(-2*(-1)**u if n%2 else 0))
            m = 4*n+(-1)**u
            read = ((3*n+(-1)**u)%m if n%2 else n*pow(2,-1,m)%m)
            check(read==v)
    print("All four rays and the odd tables at magnitudes 1..4096 passed")


def L(x):
    j = (x.bit_length()-1)//2
    h = 4**j
    return j+min(Fraction(x-h,h),1)


def dyadic():
    for x in range(1,4097):
        d = x.bit_length()-1
        ell = d + Fraction(x-2**d,2**d)
        check(L(4*x)==L(x)+1 and L(x)+L(2*x)==1+ell)
    for b in range(2,129):
        n = 2**(b-2)
        for sign in (1,-1):
            m = 4*n+sign
            orbit = []
            r = 1
            while True:
                orbit.append(r)
                r = 2*r % m
                if r==1:
                    break
            check(len(orbit)==(2*b if sign==1 else b))
            check(((m-1) in orbit)==(sign==1 or b==2))
        if b==2:
            continue
        sigma = (-1)**b
        m = 4*n+sigma
        q = (2*n+sigma)//3
        check(m==6*q-sigma and gcd(3,m)==1 and (4*n-sigma)%3==0)
        check(C(q,-sigma)==2*n and C(2*n,-sigma)==n)
        check((m%24,q%4)==((17,3) if sigma==1 else (7,1)))
        if sigma==1:
            check((2*isqrt(n))**2 % m==m-1)
        if b in (3,4,5,6,7,8):
            print("n, m-, m+, sign, Q, opposite-step output:",
                  n,4*n-1,4*n+1,sigma,q,C(q,-sigma))
    print("Dyadic corners b=2..128 and staircase at x=1..4096 passed")


if __name__=="__main__":
    fruit()
    table()
    dyadic()
