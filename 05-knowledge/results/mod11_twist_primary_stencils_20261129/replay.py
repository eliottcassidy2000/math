from math import gcd,prod,isqrt

def mul(x,y):
    a,b=x;c,d=y
    return a*c-2*b*d,a*d+b*c+b*d

def power(x,n):
    z=(1,0)
    while n:
        if n&1:z=mul(z,x)
        x=mul(x,x);n//=2
    return z

def group(m,eps):
    a,b=power((-3*eps,2*eps),m);a-=1
    g=gcd(a,b)
    return g,(a*a+a*b+2*b*b)//g

def v(n,l):
    s=0
    while n%l==0:s+=1;n//=l
    return s

def factors(l,m,eps):
    if l==2:return (1,3 if eps==1 else 2) if m%2 else (v(m,2)+2,v(m,2)+3)
    if l==3:return (1+v(m,3),)*2 if m%8==0 else (0,0)
    if l==7:return (v(m,7),1+v(m,7)) if m%(6 if eps==1 else 3)==0 else (0,0)
    if l==11:return (0,1+v(m,11)) if m%(10 if eps==1 else 5)==0 else (0,0)
    raise ValueError(l)

def order(p,roots):
    Q={x*x%p for x in range(1,p)}
    return 1+sum(1 if y==0 else 2 if y in Q else 0 for x in range(p)
                 for y in [prod((x-r)%p for r in roots)%p])

def prime(p):return p>=2 and not any(p%d==0 for d in range(2,isqrt(p)+1))

def halving():
    allshapes=0
    for p in range(3,500,4):
        if not prime(p):continue
        Q={x*x%p for x in range(1,p)}
        sqrt={x*x%p:x for x in Q}
        us=[u for u in Q if (u*u-1)%p in Q]
        assert len(us)==(p-3)//4
        yes=[u for u in us if (u+1)%p in Q]
        assert len(yes)==(p-(3 if p%8==3 else 7))//8
        for u in us:
            n=order(p,(0,-1,-u*u))
            assert (n%16==0)==(u in yes)
            if u in yes:
                s,t=sqrt[u],sqrt[(1+u)%p]
                assert (n%32==0)==(((1+s)%p in Q)==((1+t)%p in Q))
        allshapes+=len(us)
    assert allshapes==2855
    from itertools import combinations
    assert [(order(31,r),order(31,[3*x%31 for x in r]))
            for r in combinations([0,1,2,4],3)]==[(32,32),(40,24),(32,32),(36,28)]

def main():
    assert [order(11,r) for r in [(0,1,3),(0,2,6)]]==[16,8]
    for eps in [1,-1]:
        a,b=2,-4*eps
        for m in range(1,401):
            d,e=group(m,eps)
            assert e%d==0 and d*e==11**m+1-b
            a,b=b,-4*eps*b-11*a
            for l in [2,3,7,11]:
                assert (v(d,l),v(e,l))==factors(l,m,eps)
        assert group(2,eps)==(8,16)
        for ls,m,ab in [([2,3,11],40,(96,2112)),([2,3,7,11],120,(288,44352))]:
            assert next(k for k in range(1,m+1) if all(factors(l,k,eps)[1] for l in ls))==m
            assert tuple(prod(l**factors(l,m,eps)[i] for l in ls) for i in range(2))==ab
    h=[2048,9,11]
    from itertools import combinations
    term=lambda S: prod(x-(i in S) for i,x in enumerate(h))
    assert sum((-1)**(k+1)*sum(term(S) for S in combinations(range(3),k))
               for k in range(1,4))==202751
    assert term([0,1,2])==163760
    halving()
    print("quadratic-lattice group law, primary thresholds and 2,855 halving shapes checked")
if __name__=='__main__':main()
