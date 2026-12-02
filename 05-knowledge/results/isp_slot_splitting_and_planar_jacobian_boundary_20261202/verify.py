from fractions import Fraction as Q
from math import comb
from itertools import product

# Each term has format (x degree,y degree,z degree,coefficient).
F=[
[(0,0,1,1),(1,1,1,3),(2,2,1,3),(3,3,1,1),(0,2,0,4),(1,3,0,7),(2,4,0,3)],
[(0,1,0,1),(1,0,1,3),(2,1,1,6),(3,2,1,3),(1,2,0,12),(2,3,0,9)],
[(1,0,0,2),(2,1,0,-3),(3,0,1,-1)]
]
def translated(P,at):
    z={}
    for *deg,w in P:
        for idx in product(*(range(d+1) for d in deg)):
            q=Q(w)
            for d,i,x in zip(deg,idx,at): q*=comb(d,i)*x**(d-i)
            z[idx]=z.get(idx,0)+q
    return z
def matmul(A,B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
centers=[(Q(0),Q(0),-Q(1,4)),(Q(1),-Q(3,2),Q(13,2))]
invs=[[[0,0,Q(1,2)],[0,1,Q(3,8)],[1,0,0]],
      [[2,0,-Q(1,4)],[3,Q(1,4),-Q(3,16)],[-26,-Q(3,4),Q(27,16)]]]
r=Q(1,512)
for point,inv in zip(centers,invs):
    L=[translated(P,point) for P in F]
    assert [p.get((0,0,0),0) for p in L]==[-Q(1,4),0,0]
    J=[[p.get(s,0) for s in [(1,0,0),(0,1,0),(0,0,1)]] for p in L]
    assert matmul(inv,J)==[[1,0,0],[0,1,0],[0,0,1]]
    assert max(sum(abs(a) for a in row) for row in inv)<29
    for row in inv:
        s=sum(abs(sum(c*p.get(k,0) for c,p in zip(row,L)))*r**sum(k)
              for k in set().union(*L) if sum(k)>=2)
        assert s<r/2
assert 29*Q(1,32768)<r/2
