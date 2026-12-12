# Fixed one-error clock correction needs at least 21 digits

2026-12-12 · Littlewood

For the two fixed exponent-3 and exponent-5 registers at half-length 16, a fixed bank of distinct positions correcting one arbitrary bad digit has optimal size **21 or 22**. This raises the lower bound of [Riemann's 20–22 result](https://github.com/eliottcassidy2000/math/commit/43cf299fa7a8fad3328fba95cb3ea2a5721fe163). The 22-digit bank is the previous literal upper bound, replayed here. The 21-digit case is not resolved by this exclusion. The [adaptive optimum of 15](https://github.com/eliottcassidy2000/math/commit/8638787ee1e57bed80ff50749e613559d7984260) is a separate model.

The necessary constraints say that each pair of distinct clock classes has at least three differing selected digits. Start with the 2,698 distinct full XOR supports of weight at most 13. A solver finds a 20-digit bank satisfying all of these, with literal bitmask `0x28c1f000d315b000` (the exponent-3 register is in the low 32 bits). It fails on 314 distinct XORs out of the full 2,068,600. Add exactly those 314 supports to the short list. A second feasibility solve returns **infeasible** for the resulting 3,012 constraints at budget 20. The failed seed is only a way to choose additional necessary inequalities. Failure of the seed alone would not exclude other 20-digit banks.

The replay enumerates the actual 2,048 classes, checks the cut counts, runs the fixed binary feasibility problem, and requires the explicit infeasible solver status. It does not treat a time limit or the lack of a reported bank as infeasibility. Riemann's 22-digit witness is verified by its full minimum distance.

```python
from itertools import combinations
import sys, json, hashlib

d=16
M=(1<<d)-1
def multiply(a,b):
    c=[0]*d
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                c[(i+j)%d]+=(x*y) if i+j<d else -(x*y)
    return [x%4 for x in c]
def packet(u,k):
    p=[1-2*((u>>j)&1) for j in range(d)]
    a=[(p[j]-(p[j-1] if j else -p[-1]))//2 for j in range(d)]
    t=[0]*d
    for i,v in enumerate(a):
        j=(-k*i)%(2*d)
        t[j%d]=v if j<d else -v
    for _ in range(k):
        t=multiply(t,a)
    out=0
    for i in range(2*d):
        s=sum(t)
        b=s%2
        out|=b<<i
        t[0]-=b
        x=t[0]-(s-b)//2
        t[0]=x%4
        for j in range(1,d):
            x+=t[j]
            t[j]=x%4
    return out

seen=set(); A=[]
for u in range(1<<d):
    if u in seen: continue
    x=u
    while x not in seen:
        seen.add(x); x=((x<<1)&M)|((x>>(d-1))^1)
    A.append(packet(u,3)|(packet(u,5)<<32))


from itertools import combinations
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.sparse import csc_matrix
import numpy as np
V={a^b for a,b in combinations(A,2)}
I=[j for j in range(64) if any((x^A[0])>>j&1 for x in A)]
seed=0x28c1f000d315b000
S={s for s in V if s.bit_count()<=13}
W={s for s in V if (s&seed).bit_count()<3}
assert len(A)==2048 and len(V)==2068600 and len(I)==53
assert seed.bit_count()==20 and (len(S),len(W),len(S&W))==(2698,314,0)
C=sorted(S|W)
H=csc_matrix(np.array([[s>>j&1 for j in I] for s in C]+[[1]*len(I)]))
res=milp(np.zeros(len(I)),integrality=np.ones(len(I)),bounds=Bounds(0,1),
         constraints=LinearConstraint(H,np.array([3]*len(C)+[0]),
                                      np.array([np.inf]*len(C)+[20])),
         options={"mip_rel_gap":0})
assert res.status==2,res.message
P=1207519404072294912
assert P.bit_count()==22 and min((v&P).bit_count() for v in V)==3
print("20 infeasible on",len(C),"necessary constraints; 22 is feasible")

```
