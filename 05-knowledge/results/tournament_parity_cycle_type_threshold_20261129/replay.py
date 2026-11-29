from collections import Counter
from fractions import Fraction
from math import factorial, gcd, prod

def parts(n, lo=1):
    if not n:
        yield ()
    for a in range(lo,n+1):
        for tail in parts(n-a,a):
            yield (a,*tail)

def fix(a,e):
    c=len(a)
    O=sum(x//2 for x in a)+sum(gcd(x,y) for i,x in enumerate(a) for y in a[i+1:])
    if not e and all(x%2 for x in a):
        return 1<<(O-c+1)
    f=a.count(1) if e else 0
    if e and f>2:
        return 0
    b=a[f:]
    if any(x%2 for x in b) or len({x&-x for x in b})>1:
        return 0
    if f and any(x%4!=2 for x in b):
        return 0
    return 1<<(O-c+int(bool(f)))

def eliminate(a,e):
    n=sum(a)
    perm=[]
    for l in a:
        st=len(perm)
        perm.extend(st+(i+1)%l for i in range(l))
    edges=[(i,j) for i in range(1,n) for j in range(i+1,n)]
    index={p:1<<k for k,p in enumerate(edges)}
    unit=1<<len(edges)
    def orient(i,j):
        if i>j:
            return unit^orient(j,i)
        return index.get((i,j),0)
    rowspace={}
    for i,j in edges:
        u,v,w=perm[0],perm[i],perm[j]
        row=index[i,j]^orient(u,v)^orient(v,w)^orient(u,w)^(unit if e else 0)
        coeff=row&(unit-1)
        while coeff:
            k=coeff.bit_length()-1
            if k not in rowspace:
                rowspace[k]=row
                break
            row^=rowspace[k]
            coeff=row&(unit-1)
        if row==unit:
            return 0
    return 1<<(len(edges)-len(rowspace))

def census(n):
    ab=[Fraction(0) for _ in range(4)]
    for p in parts(n):
        z=prod(x**m*factorial(m) for x,m in Counter(p).items())
        for e in range(2):
            a=Fraction(fix(p,e),z)
            chi=(-1)**(n-len(p)+e*(n//2))
            ab[e]+=a
            ab[e+2]+=chi*a
    A,B,AC,BC=ab
    out=(A,B,(A+B)/2,A-AC,(A+B-AC-BC)/2)
    assert all(t.denominator==1 for t in out)
    return tuple(map(int,out))

def verify():
    checks=0
    for n in range(2,15):
        for p in parts(n):
            for e in range(2):
                assert fix(p,e)==eliminate(p,e),(p,e)
                checks+=1
    print('Direct rooted elimination checks:',checks)
    assert fix((22,),0)==fix((22,),1)==1024
    assert fix((24,),0)==fix((24,),1)==2048
    expect={6:(6,6,6,4,6),8:(79,59,69,2,46),10:(19576,1656,10616,560,1656),
            12:(75369960,163448,37766704,176,140160)}
    for n in range(4,25,2):
        out=census(n)
        print(n,*out)
        if n in expect:
            assert out==expect[n]
        L=n&-n
        assert max(fix(p,0) for p in parts(n) if (n-len(p))%2)==1<<(n*(n-2)//(2*L))
        m=n*(n-2)//4
        assert fix((1,1)+((2,)*((n-2)//2)),1)==1<<m
if __name__=='__main__':
    verify()
