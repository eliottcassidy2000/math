from fractions import Fraction
from itertools import combinations
from math import isqrt, prod

A = (3, 3363, 6723)
L = (1, 2113, 9406)

def b(n):
    m = n+1
    return (3*m-isqrt(5*m*m)-1)//2

def carry(x,y):
    return b(x)+b(y)-b(x+y)

def tag(n):
    return n%6,b(n)%2,tuple(carry(a,n) for a in A),b(n)-b(n-1)

def square(n):
    return n >= 0 and isqrt(n)**2 == n

def biclique(a,l):
    assert len(set(a+l)) == len(a+l)
    assert all(square(x+y) for x in a for y in l)
    assert not any(square(x+y) for row in (a,l) for x,y in combinations(row,2))

def proper(n):
    out=set()
    for z in range(2,isqrt(n)+1):
        if n%z==0: out.update((z,n//z))
    return out

def factor(n):
    p=2
    while p*p<=n:
        if n%p==0:
            e=0
            while n%p==0:n//=p;e+=1
            yield p,e
        p+=1
    if n>1:yield n,1

def defect(n):
    f=dict(factor(n))
    return len(proper(n))-sum(all(e==1 for _,e in factor(d)) for d in proper(n))-sum(p!=n for p in f)

def v3(n):
    return dict(factor(n)).get(3,0)

def strands(n):
    return (tuple(sum((n+d)%3==r for d in proper(n)) for r in range(3)),
            tuple(sum(v3(d)%3==r for d in proper(n)) for r in range(3)))

def gap_hist(n):
    return tuple(sum((n-2*x)%3==r for x in range(1,(n+1)//2)) for r in range(3))

def square_rank(s):
    # All square products, including the empty product, are the kernel.
    k=sum(square(prod(l)) for n in range(len(s)+1) for l in combinations(s,n))
    assert k & (k-1)==0
    return len(s)-(k.bit_length()-1)

def check():
    biclique(A,L)
    assert tuple(b(a) for a in A)==(1,1284,2568)
    assert tuple(tag(l) for l in L)==((1,0,(0,-1,0),0),(1,1,(0,-1,0),0),(4,1,(0,0,0),1))
    lo,hi=Fraction(381966011,10**9),Fraction(381966012,10**9)
    assert 0<3-2*hi and (3-2*hi)**2<5<(3-2*lo)**2
    thresholds=[(1+b(n)-(n+1)*hi,1+b(n)-(n+1)*lo) for n in (3363,3,0,6723)]
    assert all(a[1]<c[0] for a,c in zip(thresholds,thresholds[1:]))
    assert {tag(l)[2] for l in (1,2,4,20)}=={(0,-1,0),(0,0,0),(-1,-1,0),(0,0,1)}
    for l,z in zip(L,(37,19,28)):
        assert tag(l)==tag(z) and not all(square(a+z) for a in A)
        assert all(tag(x)!=tag(l) or x in L for x in range(1,z))
    assert [dict(factor(a)) for a in A]==[{3:1},{3:1,19:1,59:1},{3:4,83:1}]
    assert tuple(defect(a) for a in A)==(0,-3,3)
    assert tuple(strands(a) for a in A)==(((0,0,0),(0,0,0)),((3,1,2),(3,3,0)),((7,0,1),(3,3,2)))
    assert tuple(gap_hist(a) for a in A)==((0,1,0),(560,561,560),(1120,1121,1120))
    p,q,r=5,7,11
    assert tuple(defect(a) for a in (p,3*p,2*p*q*r))==(0,-2,-4)
    assert tuple(defect(a) for a in (p,p**3,p*p*q*r))==(0,0,0)
    B=(3,7803,15603)
    assert [tag(a) for a in B]==[tag(a) for a in A]
    assert square_rank(A)==3 and square_rank(B)==2
    # A real induced square-sum biclique with the very same normalized gap.
    mul= (126001,3765)
    assert mul[0]**2-1120*mul[1]**2==1
    s,m=1,0
    for k in range(1,34):
        s,m=s*mul[0]+1120*m*mul[1],s*mul[1]+m*mul[0]
        BB=tuple(3+i*3360*m*m for i in range(3))
        assert BB[1]==3*s*s
        if [tag(a) for a in BB]==[tag(a) for a in A]: break
    assert k==33 and square_rank(BB)==2
    LL=tuple((l+3)*m*m-3 for l in L)
    biclique(BB,LL)
    assert all(x+y==m*m*(a+l) for x,a in zip(BB,A) for y,l in zip(LL,L))
    print('Pell witness k=33, scale root digits:',len(str(m)))
    print('The rank-three and rank-two induced K3,3 witnesses have matching anchor tags and identical normalized cross-sums.')

if __name__=='__main__':check()
