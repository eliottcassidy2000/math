"""Exact rational inverse certificate for a Jacobi triple-count model."""
from fractions import Fraction as Q
from itertools import permutations
from math import factorial
from decimal import Decimal, localcontext

SCALE = 10**42


def check(ok):
    if not ok:
        raise ArithmeticError("inverse certificate failed")


def fl(x):
    return x.numerator // x.denominator


def ce(x):
    return -fl(-x)


def cut(x):
    return Q(fl(x*10**60), 10**60)


def atan_pair(m):
    # Alternating bounds, even number of terms ends with a negative term.
    s = sum(Q((-1)**i, (2*i+1)*m**(2*i+1)) for i in range(52))
    return s, s + Q(1,105*m**105)


def intervals():
    al,ah = atan_pair(5)
    bl,bh = atan_pair(239)
    lo = cut(16*al-4*bh)
    hi = cut(16*ah-4*bl)+Q(1,10**60)
    check(3<lo<hi<4)
    # Lower and upper bounds for exp(pi), then for 4 exp(-pi).
    def partial(x):
        s = Q(1)
        for i in range(85,0,-1):
            s = 1+s*x/i
        return s
    el = partial(lo)
    eh = partial(hi) + hi**86/factorial(86)/(1-hi/87)
    c = cut(4/eh)
    d = cut(4/el)+Q(1,10**60)
    def bound(k):
        return (fl(SCALE*c*lo**k/factorial(k)),
                ce(SCALE*d*hi**k/factorial(k)))
    weights = {n:bound(n-2) for n in range(3,72,2)}
    # First omitted n=73, k=71. All later ratios are at most pi^2/(72*73).
    tail = ce(SCALE*d*hi**71/factorial(71)/(1-hi**2/(72*73)))
    check(tail==1)
    return weights,tail


def jacobi(a,n):
    def legendre(p):
        k = pow(a%p,(p-1)//2,p)
        return -1 if k==p-1 else k
    prod = 1
    p = 3
    while p*p<=n:
        while n%p==0:
            prod *= legendre(p)
            n //= p
        p += 2
    return prod*legendre(n) if n>1 else prod


def cycles(n,extra=False):
    a,b = (int(jacobi(k,n)!=1) for k in (3,-3))
    if extra:
        a *= jacobi(29,n)**2
    edges = {(i,j) for i in range(4) for j in range(i+1,4)}
    for bit,arc in ((a,(0,2)),(b,(1,3))):
        if bit:
            edges.remove(arc)
            edges.add(arc[::-1])
    def good(word):
        return all((u,v) in edges for u,v in zip(word,word[1:]))
    H = sum(good(w) for w in permutations(range(4)))
    C = sum(good((0,)+t+(0,)) for t in permutations((1,2,3)))
    check(H==1+2*a+2*b and C==a*b)
    return C


def decimal(x):
    with localcontext() as ctx:
        ctx.prec = 60
        return format(Decimal(x)/Decimal(SCALE),'.42f')


def recover(weights,tail):
    # Union of the prefix and nearest-rounding intervals, endpoints relaxed.
    middle = 996939139550*SCALE//10**12
    left = middle-SCALE//(2*10**12)
    right = middle+SCALE//10**12
    for label,lower,upper in [('prefix',middle,right),
                              ('rounded',left,middle+SCALE//(2*10**12))]:
        states = [((),0,0)]
        for n in range(5,28,2):
            future = sum(v for k,(u,v) in weights.items() if k>n)+tail
            A,B = weights[n]
            states = [(s+(b,),lo+b*A,hi+b*B)
                      for s,lo,hi in states for b in (0,1)
                      if lo+b*A<=upper and hi+b*B+future>=lower]
        for s,lo,hi in states:
            check(lower<lo and hi+future<upper)
        print("Binary supports through 27,",label,
              [[i for i,b in zip(range(5,28,2),s) if b] for s,lo,hi in states])
    # The six weights include n=15 as the first contribution in class 3.
    coeff = []
    for first in range(5,16,2):
        rows = [weights[n] for n in range(first,72,12)]
        coeff.append((sum(x for x,y in rows),sum(y for x,y in rows)+tail))
    print("Separate maximum counts, classes 5,7,9,11,1,3:",
          [right//x for x,y in coeff])
    hits = []
    def visit(i,lo,hi,path):
        a,b = coeff[i]
        top = (right-lo)//a
        if i==5:
            bottom = max(0,-((hi-left)//b))
            for j in range(bottom,top+1):
                hits.append(path+(j,))
        else:
            for j in range(top+1):
                visit(i+1,lo+j*a,hi+j*b,path+(j,))
    visit(0,0,0,())
    print("Surviving nonnegative mod-12 profiles:",hits)
    check(hits==[(1,0,1,0,0,1)])
    for extra in (False,True):
        lo,hi = 0,tail
        for n in range(3,1001,2):
            r = cycles(n,extra)
            check(r==int(n%12 in (3,5,9) and (not extra or n%29!=0)))
            if 5<=n<=71:
                l,h = weights[n]
                lo += r*l
                hi += r*h
        check(middle<lo<hi<middle+SCALE//(2*10**12))
        print("Extra modulus 29",extra,"rho between",decimal(lo),decimal(hi))
        if not extra:
            a,b = weights[3]
            print("With n=3 restored, between",decimal(lo+a),decimal(hi+b))


if __name__=='__main__':
    recover(*intervals())
