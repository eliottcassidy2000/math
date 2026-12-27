"""Cost of the rows witnessing wraps. All quantities are integers."""
from collections import Counter
from math import isqrt
from check_energy import possible


def ceil(a, b):
    return (a+b-1)//b


def contact_cost(b, length, size, capacity):
    """Least extra units forced by the chosen witnesses outside row i."""
    if not b:
        return 0
    needs = []
    for p in range(1,min(b,size)+1):
        coeff = length+(b-p+1)**2+p-1
        cost = ceil(4900*b*b,coeff)
        needs.append(ceil(cost-capacity,71)-2*p)
    return max(0,min(needs))


def screen(h,s,r,V,q,u,inside,other,a):
    # i minimizes v in the support, with ties favoring members of C.
    lo = max(0,V-52*(r-1))
    if not inside and other and V==104:
        return "tie"
    excess = h-2*(lo+1)
    assert excess>=0
    together = r==2 and excess<2*(s-2)
    hidden = int(other and together)
    length = s-inside
    slots = length-hidden
    if slots*u<70:
        return "width"
    cap = h-s-lo*inside
    free = cap-lo*hidden
    if free<0:
        return "contacts"
    need = contact_cost(q-a,h-1-a*(s-1),length,cap)
    if r==2 and not other:
        need += max(0,ceil(4900-52*s,71*s)-2)
    R = 52+71*(2+240-2*h-need)
    A = u*u+ceil((70-u)**2,slots-1)
    if R<A:
        return "row"
    z = isqrt((R-A)*(h-s))

    def minimum(x):
        return max(0,56-z//(x-1)) if x>=2 else 0
    m = minimum(u)
    n = minimum(ceil(70-u,slots-1))
    if m+n>free:
        return "two largest"
    if 56*(70-u-(slots-1))>(slots-1)*z+(free-m)*(u-1):
        return "remaining mass"
    base = ceil(V*(V-r),r) if together else lo*(lo-1)
    columns = max(q,57*r-V-r*r//2-r*(r-1)//2)
    if columns*s*(s-2)+base+m*(m-1)+n*(n-1)>h*(h-58):
        return "incidence"
    if a>=1 and s>2:
        width = excess+2*(excess//(s-2))
        if 140*a>52+isqrt(R*width)+isqrt(R*h):
            return "signed sum"
    return "unexcluded"


if __name__=="__main__":
    tests=Counter()
    first = possible(240)[1]
    print("coarse tuples before choosing the maximum entry",len(first))
    print("support multiplicities",sorted(Counter(row[2] for row in first).items()))
    examples=[]
    for h,s,r,V,q,u0 in first:
        assert r in (1,2)
        U = min(35,isqrt(52+71*(2+120-h)))
        # u0 is the first size passing the old test. Include every larger size.
        for u in range(u0,U+1):
            for inside in range(2):
                for other in range(r):
                    for a in range(q*inside+1):
                        args=(h,s,r,V,q,u,inside,other,a)
                        result=screen(*args)
                        tests[result]+=1
                        if result=="unexcluded":
                            examples.append(args)
    print("exclusions",sorted(tests.items()))
    print("survivors",len(examples),examples[:5])
    assert not examples
    assert [k for k in range(-140,141) if k%15==7 and (k*k+k-56)%71==0]==[-8,7]
    print("nonbinary score at least",154336+71*242)
