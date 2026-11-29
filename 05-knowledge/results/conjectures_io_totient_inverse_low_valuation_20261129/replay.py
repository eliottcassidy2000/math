#!/usr/bin/env python3
from array import array
from fractions import Fraction
N=2_000_000
phi=array('I',range(N+1))
for p in range(2,N+1):
    if phi[p]==p:
        for u in range(p,N+1,p):
            phi[u]-=phi[u]//p
first=array('I',[0])*(N+1)
for n in range(1,N+1):
    a=phi[n]
    if not first[a]:
        first[a]=n
for t in range(10):
    rows=[(a,first[a]) for a in range(1<<t,N+1,1<<(t+1)) if first[a]]
    assert rows
    a,n=max(rows,key=lambda pair:Fraction(pair[1],pair[0]))
    ev=next(((a,n) for a,n in rows if not n%2),None)
    if t<=4:
        assert ev is None
    print(t,len(rows),a,n,str(Fraction(n,a)),ev)
assert first[1]==1 and first[2]==3 and first[588]==1029
def check(B,C,factorsB,factorsC):
    from math import prod
    assert C<B and prod(q**e for q,e in factorsB)==B and prod(q**e for q,e in factorsC)==C
    v=lambda ls:prod((q-1)*q**(e-1) for q,e in ls if e)
    assert v(factorsB)==v(factorsC)
for e in range(1,31):
    C,fc=(17,[(17,1)]) if e==1 else (123,[(3,1),(41,1)]) if e==2 else (101*5**(e-2),[(101,1),(5,e-2)])
    check(12*5**e,C,[(2,2),(3,1),(5,e)],fc)
    check(8*5**e,C,[(2,3),(5,e)],fc)
    C,fc=(219,[(3,1),(73,1)]) if e==1 else (157*13**(e-1),[(157,1),(13,e-1)])
    check(36*13**e,C,[(2,2),(3,2),(13,e)],fc)
for b in range(3,31):
    for q,j in [(7,1),(19,2),(163,4)]:
        if b>j:
            check(4*3**b,q*3**(b-j),[(2,2),(3,b)],[(q,1),(3,b-j)])
for b in range(2,31):
    check(16*3**b,35*3**(b-1),[(2,4),(3,b)],[(5,1),(7,1),(3,b-1)])
print('Parametric surgery formulas replayed.')
