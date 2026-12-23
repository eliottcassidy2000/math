"""Arithmetic and direct path-count checks for prescribed partners."""
from math import gcd, isqrt
from itertools import product
from chan_pak_independent_questions import apex, covers, check, word_value, increments


def prime(n):
    return n>1 and all(n%i for i in range(2,isqrt(n)+1))


def binary(v):
    return tuple(1-int(c) for c in reversed(bin(v-1)[2:]))


def inverse(w):
    return 1+sum((1-x)<<i for i,x in enumerate(w))


def height(w):
    return 1+sum(2**(j-i-1)+(j==i+1)
                 for i,x in enumerate(w) if x
                 for j in range(i+1,len(w)) if not w[j])


def primitive_word(v):
    w = binary(v)
    check(w[0]==1 and w[-1]==0 and inverse(w)==v,v)
    b = height(w)
    check(gcd(b,v)==1 and b==word_value(w,1,1<<(len(w)+2)),(b,v))
    for p in range(3,len(w)+2,2):
        if prime(p) and b%p==0:
            check(any(word_value(w,i,p) for i in range(1,(p+1)//2)),(p,w))
    return b


def transpose(A):
    return tuple(sum(1<<i for i,r in enumerate(A) if r>>j&1) for j in range(len(A)))


def direct(a,b):
    A = transpose(apex(a))+(0,)
    B = apex(b)
    n = len(A)
    cross = ((1<<len(B))-1)<<n
    T = [r|cross for r in A]+[r<<n for r in B]
    for i in range(n-1):
        T[i] |= 1<<(n-1)
    T[n-2] ^= 1<<(len(T)-1)
    T[-1] |= 1<<(n-2)
    return covers(tuple(T))[1]


def rank(A,p):
    A = [row[:] for row in A]
    r = 0
    for i in range(len(A[0])):
        for j in range(r,len(A)):
            if A[j][i]%p:
                A[j],A[r] = A[r],A[j]
                break
        else:
            continue
        t = pow(A[r][i],-1,p)
        for j in range(r+1,len(A)):
            a = A[j][i]*t%p
            A[j]=[(x-a*y)%p for x,y in zip(A[j],A[r])]
        r += 1
    return r


def mixed():
    for p in range(3,102,2):
        if not prime(p):
            continue
        A = []
        for z in range(1,(p+1)//2):
            row = []
            for j in range(1,p+1):
                def psi(t):
                    if not t:
                        return 0
                    rat = (t+1)*pow(t,-1,p)%p
                    return (pow(rat,-j,p)-pow(rat,j,p))*pow(t*(t+1),-1,p)
                v = (psi(z)-psi(z-1)-int(z==j==1))%p
                check(v==(increments(p,p,z,j)-increments(p,p,z,0))%p,(p,z,j))
                row.append(v)
            A.append(row)
        check(rank(A,p)==len(A),p)
    for s in range(1,9):
        for i,j in product(range(s),repeat=2):
            d = s+1+j-i
            check(2**(d-2)==(1<<(s-1-i))*(1<<j),(i,j,s))
    print('mixed switch ranks through 101 and dyadic matrix entries through 8')


def rule90():
    for k in range(1,12):
        seen = set()
        for w in product((0,1),repeat=k):
            trace = []
            x = w
            while x:
                trace.append(x[0])
                x = tuple(abs(a-b) for a,b in zip(x,x[1:]))
            check(tuple(trace)==tuple(sum(t for j,t in enumerate(w) if j&i==j)%2
                                      for i in range(k)),(k,w))
            seen.add(tuple(trace))
        check(len(seen)==1<<k,k)
    print('invertible binary left boundaries through 11 bits')


def normalized_errors():
    # A finite control for the counting measure, with a sparse binary
    # left library in place of the asymptotic box theorem.
    for p in (10007,70049,100003,700021):
        seen = {}
        size = {}
        for u in range(3,50,2):
            h = height(binary(u))
            if gcd(h,u)!=1:
                continue
            lo = (p+2*u+h-1)//(2*u+h)
            for v in range(lo|1,p//(2*u)+1,2):
                B = p-2*u*v
                if B<=0 or B%h:
                    continue
                b0 = B//h
                if gcd(b0,v)!=1:
                    continue
                b = height(binary(v))
                e = (b-b0)//2
                check(2*h*e==h*b+2*u*v-p,(p,h,u,b,v))
                check((h*((b-1)//2)+u*v-(p-h)//2-h*e)%64==0,e)
                if h<2*v:
                    check(p*pow(b0,-1,2*v)%(2*v)==h,(p,h,u,v))
                    check((e,v) not in seen,(p,e,v))
                    seen[e,v] = (h,u)
                    size[e] = size.get(e,0)+1
        check(len(seen)==sum(size.values()) and size,p)
        print('target, pairs, error bins, peak',p,len(seen),len(size),max(size.values()))


def main():
    normalized_errors()
    rule90()
    mixed()
    words = [w for n in range(1,4) for w in product((0,1),repeat=n)]
    for a,b in product(words,repeat=2):
        check(direct(a,b)==height(a)*height(b)+2*inverse(a)*inverse(b),(a,b))
    for v in range(3,2048,2):
        w = binary(v)
        W = sum(x<<(len(w)-1-i) for i,x in enumerate(w))
        check(abs(height(w)*2**len(w)-v*W)<=(2*len(w)+2)*2**len(w),v)
    print('196 physical joins and 1023 slope checks')
    for p,u,v,a,c in ((1360763,7,81647,7,519749),
                      (1000000021,3253,119947,50049,52299)):
        check(prime(p),p)
        for N,x,y in ((p,u,v),(7*p,a,c)):
            h,b = primitive_word(x),primitive_word(y)
            check(h*b+2*x*y==N and (N-2*x*y)//h==b,(N,x,y))
            print(N,(h,x),(b,y),'vertices',len(binary(x))+len(binary(y))+3)
    # Hostile control. These two G=1 inputs meet the equation modulo 2h,
    # but the target's formal first coordinate differs by two.
    h,b = primitive_word(7),primitive_word(13)
    target = h*(b-2)+2*7*13
    check(h*b+2*7*13-target==2*h and gcd(b-2,13)==1,target)


if __name__=='__main__':
    main()
