"""Strong one-apex Zeckendorf words hitting arbitrary path residues."""
from itertools import product
from math import gcd
from functools import lru_cache


def check(ok):
    if not ok:
        raise ArithmeticError("Zeckendorf word check failed")


def count(w, modulus=None):
    p = h = 0
    for b in w:
        if not b:
            h += p+(p&1)
        p = 2*p+b
        if modulus:
            p %= 2*modulus
            h %= modulus
    return h+1


def subset(w):
    n = len(w)
    row = [sum(1<<j for j in range(i+1,n)) + ((1-b)<<n) for i,b in enumerate(w)]
    row.append(sum(b<<i for i,b in enumerate(w)))
    @lru_cache(None)
    def dp(i,s):
        return 1 if not s else sum(dp(j,s^(1<<j))
                                    for j in range(n+1) if (row[i]&s)>>j&1)
    return sum(dp(i,((2<<n)-1)^(1<<i)) for i in range(n+1))


@lru_cache(None)
def shifts(m,L):
    # Equal forward and backward sums in the odd ring.
    r = (m*m).bit_length()
    partial = {(0,0):0}
    for i in range(r):
        a,b = pow(2,L*i,m), pow(2,-L*i,m)
        for (u,v),x in list(partial.items()):
            y = x | (1<<i)
            pair = ((u+a)%m,(v+b)%m)
            if pair in partial:
                z = partial[pair]
                s = [((y>>j)&1)-((z>>j)&1) for j in range(r)]
                while not s[0]:
                    s.pop(0)
                s = tuple(q*s[0] for q in s)
                check(all(sum(q*pow(2,sgn*j*L,m) for j,q in enumerate(s))%m==0
                          for sgn in [1,-1]))
                return s
            partial[pair]=y
    raise ArithmeticError("pigeonhole failure")


def packet(w,x,q,k,t,m):
    # If m==1 emit a dyadic bank. Otherwise emit an odd bank.
    L = 3*k+t+6+(t if m>1 else 0)
    s = shifts(m,L) if m>1 else (1,)
    for outer in range(3 if m>1 else 1):
        for kind,rev in product(range(3),range(2)):
            for j,d in enumerate(s):
                start = len(w)
                w.extend([0]*L)
                if not d:
                    continue
                for i in range(k):
                    digit = ((x>>(3*i+q))&1)^rev^(d<0)
                    pos = start+3*(k-1-i)
                    if kind==0:
                        w[pos]=digit
                    else:
                        w[pos+(digit^(kind-1))]=1
                if not j and not kind and rev==int(outer!=0):
                    off = 3*(k-1)+2+q+(outer!=0)+(t if m>1 else 0)
                    w[start+off]=1


def construct(N,r,extra=0):
    check(N>=1 and (N%2 or r%2) and extra>=0)
    t = (N&-N).bit_length()-1
    m = N>>t
    d,k = (t+1)//3,(m.bit_length()+2)//3
    def make(a,b,h):
        gap = 2*t+3
        w = [0]*(5*gap+extra)
        w[0]=1
        for j in range(h):
            w[gap*(1+2*j)]=w[gap*(2+2*j)]=1
        for q in range(3):
            if d:
                packet(w,a,q,d,t,1)
            if m>1:
                packet(w,b,q,k,t,m)
        return w

    z = count(make(0,0,0),N)
    a = ((z-r)%(1<<t))//2
    g = gcd(m,3)
    h = 0
    if g==3:
        h = (2*(r-count(make(a,0,0),N)))%3
    R = count(make(a,0,h),N)
    check((R-r)%(g<<t)==0)
    b = ((r-R)//g * pow((6<<t)//g,-1,m//g))%(m//g) if m>g else 0
    w = make(a,b,h)
    check(w[0]==1 and w[-1]==0 and all(not (i&j) for i,j in zip(w,w[1:])))
    check((count(w,N)-r)%N==0)
    return w


def run():
    for n in range(2,10):
        for w in product(range(2),repeat=n):
            if w[0] and not w[-1] and not any(i&j for i,j in zip(w,w[1:])):
                loc = [i for i,b in enumerate(w) if b]
                h = 1+sum(1<<(n-i-1) for i in loc)
                h -= sum(1<<(j-i-1) for i in loc for j in loc if i<j)
                check(h==count(w)==subset(w))
    check(count((1,1,0))==5 and count((1,0,0,0))==count((1,0,1,0))==9)
    tested = 0
    for N in range(1,33):
        for extra in (0,3):
            widths = set()
            for r in range(N):
                if N%2 or r%2:
                    widths.add(len(construct(N,r,extra)))
                    tested+=1
            check(len(widths)==1)
    print("all odd-representable classes through modulus 32 at two widths",tested)
    for N in (2**30,2**13*9*5,7*23,3**4,7*31,2**7*23*3):
        for r in (1,7,21,23,39,N-1 if not N%2 else N-2):
            w=construct(N,r)
        print("modulus, width",N,len(w))


if __name__=="__main__":
    run()
