"""Replay the heterogeneous two-site boundary and the all-width family."""
from fractions import Fraction as F
from itertools import product

def test(q, a):
    d=len(q)
    words=list(product((0,1),repeat=d))
    rows=[]
    for u in words:
        row=[]
        for v in words:
            z=1
            for j,(bit,side) in enumerate(zip(u,v)):
                b=v[j+1] if j+1<d else a
                r=1-q[j] if b else q[j]
                z*= (1/r if bit==b else 0) if side==0 else (1 if bit!=b else 1-1/r)
            row.append(z)
        rows.append(row)
    all_best=cross_best=0
    for i,R in enumerate(rows):
        for l,S in enumerate(rows[:i]):
            delta=sum(abs(t-s) for t,s in zip(R,S))/2
            all_best=max(all_best,delta)
            if (sum(words[i])^sum(words[l]))&1:
                cross_best=max(cross_best,delta)
    return all_best,cross_best

for t,s,a in product(range(1,20),range(1,20),(0,1)):
    x,y=F(t,20),F(s,20)
    r=y if a==0 else 1-y
    X,Y,Z,G=1/(x*r),1/(1-x),(1-r)/((1-x)*r),(1-r)/r
    cross=max(X,Y)+Z
    exact=max(cross,X+Y-1-min(G,Y-1))
    assert test([x,y],a)==(exact,cross)
    assert (exact>cross)==(r>max(1-x/2,3-x-1/x))
for k in range(7):
    W=2**k*F(7,3)
    assert test([F(1,2)]*k+[F(4,7),F(3,4)],0)==(2*W-F(4,3),2*W-2 if k else F(28,9))
print("722 width-two grids and 7 longer chart widths verified")
