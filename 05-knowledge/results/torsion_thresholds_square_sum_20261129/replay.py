"""Replay the small flags, marked triple, and exact square-edge torsion points."""
from collections import Counter
from itertools import combinations, permutations
from math import isqrt
from fractions import Fraction as F

def square(n):
    return isqrt(n)**2==n

def square_edges(cap):
    squares=[i*i for i in range(1,isqrt(cap)+1)]
    return [(a,b,isqrt(a+b)) for a,b in combinations(squares,2) if square(a+b)]

def flags(n):
    pairs=list(combinations(range(n),2))
    tiles=[(i,j) for i,j in pairs if j-i>1]
    idx={e:k for k,e in enumerate(tiles)}
    reflection=[idx[n-1-j,n-1-i] for i,j in tiles]
    def reflect(t):return sum(1<<k for j,k in enumerate(reflection) if t>>j&1)
    def rows(t):
        A=[0]*n
        for i,j in pairs:
            if (i,j) in idx and t>>idx[i,j]&1:i,j=j,i
            A[i]|=1<<j
        return A
    partition={}
    cts={}
    for t in range(1<<len(tiles)):
        if t in partition:continue
        a=rows(t)
        paths=[p for p in permutations(range(n)) if all(a[i]>>j&1 for i,j in zip(p,p[1:]))]
        cl={sum((1-(a[p[i]]>>p[j]&1))<<k for k,(i,j) in enumerate(tiles)) for p in paths}
        assert t==min(cl)
        partition.update({m:t for m in cl})
        closed=sum(a[p[-1]]>>p[0]&1 for p in paths)
        cts[t]=(len(cl),len(paths),sum(reflect(m)==m for m in cl),closed//n)
    return cts,partition,reflect,idx

def reflection_objects():
    c=Counter();groups=Counter()
    for n in range(1,5):
        C,cl,refl,_=flags(n)
        for t,j in cl.items():
            if t>refl(t):continue
            h=C[j][1]
            c[h]+=1
            group='transitive' if h==1 else 'fixed-diamond' if n==4 and h==5 and t==refl(t) else 'remaining'
            groups[group]+=1
    assert c=={1:4,3:2,5:4}
    assert groups=={'transitive':4,'fixed-diamond':3,'remaining':3}
    print('reflection objects, by heights and by the 4+3+3 split:',c,groups)

def triple():
    C,cl,refl,idx=flags(5)
    assert [C[i] for i in (4,5,13)]==[(9,9,1,1),(9,9,3,1),(13,13,3,2)]
    out=Counter()
    full=(1<<len(idx))-1
    longest=1<<idx[0,4]
    for t,u in cl.items():
        if t&longest or t>refl(t):continue
        v=cl[t^full]
        if {u,v}<={4,5,13}:out[u,v,t==refl(t)]+=1
    assert out=={(4,5,False):1,(4,13,False):1,(5,13,True):1,(13,13,False):1}
    print('size-five distinguished triple:',[C[i] for i in (4,5,13)],out)

def double(a,b,x,y):
    # y^2=x^3+(a^2-b^2)x^2-a^2 b^2 x
    a2=a*a-b*b;a4=-(a*b)**2
    k=F(3*x*x+2*a2*x+a4,2*y)
    X=k*k-a2-2*x
    return X,k*(x-X)-y

def arithmetic():
    assert [square_edges(k) for k in (25,32,36)]==[[(9,16,5)]]*3
    for a2,b2,c in square_edges(100000):
        for a,b in ((isqrt(a2),isqrt(b2)),(isqrt(b2),isqrt(a2))):
            x=b*(b+c);y=b*c*(b+c)
            assert y*y==x*(x+a*a)*(x-b*b)
            assert double(a,b,x,y)==(b*b,0)
    print('3–4–5 square-sum edge:', square_edges(25),'order-four points:',(36,180),(24,120))

if __name__=='__main__':
    reflection_objects()
    triple()
    arithmetic()
