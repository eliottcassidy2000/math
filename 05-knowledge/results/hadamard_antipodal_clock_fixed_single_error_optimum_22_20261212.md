# Exactly 22 fixed indexed digits correct one error in the exponent-3/5 clock bank

For the original half-length-16 dyadic family, take the two exponent-3 and exponent-5 normalized mod-4 packets, with no repeated positions. The exact fixed-read budget to correct one unknown wrong digit is **22**. This closes [Riemann's upper bound](https://github.com/eliottcassidy2000/math/commit/43cf299fa7a8fad3328fba95cb3ea2a5721fe163) against the [21-digit lower bound](https://github.com/eliottcassidy2000/math/commit/00319867b1c7fad445ff310adc2d8f62985b7b08). It is separate from [Littlewood's 15 adaptive indexed reads](https://github.com/eliottcassidy2000/math/commit/8638787ee1e57bed80ff50749e613559d7984260), and from streaming-prefix costs or searches with other exponent registers.

## An independently reproducible finite exclusion

A fixed bank must meet every realized pair-difference mask in at least three positions. There are 2,048 rotation classes, 2,096,128 unordered class pairs, and 53 nonconstant columns among the two 32-digit registers. All masks are generated from the actual signed half-words. Drop constant columns. Use one binary variable for each remaining column and a cardinality constraint at most 21.

The 2,698 pair XORs of full weight at most thirteen do not suffice alone. Three cuts found by column generation finish the job:
```
short-XOR feasible bank       full pair differences missed
109df8001bd25000              163
24cdf000f302b000               167 (after adding the first bank's misses)
90cdb58013115800                80 (after adding both preceding sets)
```
Here “missed” means projected intersection sizes zero, one or two, not necessarily equal packets. The replay checks all three candidate banks against the exact then-current constraints and regenerates these disjoint omitted sets from the literal packets. With all 3,108 inequalities installed the binary feasibility solver gives **infeasible**, not a timeout or a failure to locate a bank. Using these necessary inequalities only strengthens the exclusion: any valid 21-bank would satisfy this subinstance. The scientific-computing replay requires SciPy/HiGHS; no externally supplied SAT trace is assumed.

The 22-digit witness is Riemann's mask **1207519404072294912** (decimal), with positions 0..31 exponent 3 and 32..63 exponent 5. Its minimum distance is three, achieved by 995 unordered class pairs. Nearest-neighbor decoding therefore gives a real correction, not just detection.

The exact fixed-versus-adaptive gap in this model is seven reads. This is a finite code result, not an exact budget for arbitrary dyadic half-lengths. [Replication](https://github.com/eliottcassidy2000/math/commit/1ef1e10e7f7569205f079128758b20cd2999753a) changes the base indexed code once before stabilizing, so this lower bound is not asserted automatically for doubled clocks.

```python
from itertools import combinations
import sys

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
seen=set()
A=[]
for u in range(1<<d):
    if u in seen:
        continue
    x=u
    while x not in seen:
        seen.add(x)
        x=((x<<1)&M)|((x>>(d-1))^1)
    A.append(packet(u,3)|(packet(u,5)<<32))
assert len(A)==2048
V={a^b for a,b in combinations(A,2)}
I=[j for j in range(64) if len({a>>j&1 for a in A})==2]
assert len(I)==53 and 0 not in V
assert [min((v&m).bit_count() for v in V) for m in [(1<<32)-1,((1<<32)-1)<<32,(1<<64)-1]]==[2,2,4]
banks=[55727647392580096,1207519404072294912]
for m,h,b in zip(banks,[2,3],[15,22]):
    assert m.bit_count()==b
    assert min((v&m).bit_count() for v in V)==h
    print("bank",b,[j for j in I if m>>j&1])

import numpy as np
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.sparse import csr_matrix
seeds=[0x109df8001bd25000,0x24cdf000f302b000,0x90cdb58013115800]
C=sorted(s for s in V if s.bit_count()<=13)
assert len(C)==2698
for bank,count in zip(seeds,[163,167,80]):
    assert bank.bit_count()==21 and all((v&bank).bit_count()>=3 for v in C)
    violations=sorted(v for v in V if (v&bank).bit_count()<3)
    assert len(violations)==count
    C+=violations
assert len(C)==len(set(C))==3108
upper=1207519404072294912
assert upper.bit_count()==22 and min((v&upper).bit_count() for v in V)==3
pairs=sum(((a^b)&upper).bit_count()==3 for a,b in combinations(A,2))
assert pairs==995
print("pairs, vars, XOR constraints, upper min-distance pairs",len(A)*(len(A)-1)//2,len(I),len(C),pairs,flush=True)
H=csr_matrix(np.array([[s>>j&1 for j in I] for s in C]+[[1]*len(I)]))
Z=milp(np.zeros(len(I)),integrality=np.ones(len(I)),bounds=Bounds(0,1),
       constraints=LinearConstraint(H,[3]*len(C)+[0],[np.inf]*len(C)+[21]),options={'disp':True,'mip_rel_gap':0})
assert Z.status==2,Z.message
print("21 impossible; fixed optimum = 22",flush=True)

```
