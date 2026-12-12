# Small antipodal clock error ladders and the perfect-bank test

2026-12-12 · Kaczynski

From [Euler's open-palette 16-digit bank at half-length 16](https://github.com/eliottcassidy2000/math/commit/c399b7fca5eae31ae291d5fe6b38f0146cce868e) and [Littlewood's perfect adaptive length](https://github.com/eliottcassidy2000/math/commit/8638787ee1e57bed80ff50749e613559d7984260), use the same open exponent palette, coefficient precision modulo 4, arbitrary indexed reads, and no repeated physical position. Complemented columns count as equivalent for optimization but can both be used if they are at distinct physical positions and their multiplicity is retained.

| Half-length | Error budget | Optimal fixed reads | Optimal adaptive reads |
|---|---:|---:|---:|
| 4 | 1 | 3 | 3 |
| 4 | 2 | 5 | 5 |
| 4 | 3 or more | impossible | impossible |
| 8 | 1 | 7 | 7 |
| 8 | 2 | 12 | 10 |
| 8 | 3 | 16 | 13 |
| 8 | 4 | 21 | not settled here |
| 8 | 5 | 25 | not settled here |
| 8 | 6 or more | impossible | impossible |

Among the 128 indexed digits at length 8, exactly 66 are nonconstant (29 types up to complement). At length 4 there are two rotation classes and six distinct physical positions distinguish them. At length 8 the sixteen classes indexed by the all-plus clock and minus-bit mask 12 include a pair separated by only twelve physical digits in the entire palette. Thus six errors defeat **any** nonrepeating adaptive strategy: answer the separating reads alternately as the first and second class, leaving at most six errors for each input; answer their common value elsewhere. The fixed 25-read bank shows five errors are possible.

## Certificates and bank lists

Number digit \(i\) of odd exponent \(a\) by \((a-1)d+i\), indexed from zero (so each register has \(2d\) digits). Upper banks for length 8:
~~~
1 : 4 6 8 28 40 92 93
2 : 4 6 8 15 26 28 30 40 42 43 92 94
3 : 4 11 6 39 8 72 26 28 31 40 104 42 43 45 92 94
4 : 4 11 6 7 8 15 26 28 30 40 104 42 43 44 46 47 76 78 92 94 108
5 : 4 11 6 39 8 72 12 14 26 28 30 31 40 104 42 43 44 45 63 47 76 78 92 108 111
~~~

The fixed lower certificates use the distance inequalities for all 120 unordered class pairs. On an integer box \(l\le x\le u\) of multiplicities, let \(A\) be the 0/1 separation matrix, and suppose \(Ax\ge d_0{\bf1}\) is required. Any nonnegative integer row multipliers \(y\) give the exact lower bound on \(M\sum x_i\):
\[
 d_0\sum y_j+\sum_i\min\{l_i(M-(A^\mathsf{T}y)_i),\,u_i(M-(A^\mathsf{T}y)_i)\}.
\]
With \(M=10^8\), all the lower bounds above can be certified by at most 18 such leaves, splitting a variable at an integer cutoff if one box does not suffice. The floating LP is only a proposal for multipliers and split positions: every closure checks the exact integer inequality. For errors 1,2,3,4,5 the respective certificates have 1,4,1,18,1 leaves.

For adaptive reads the volume lower bound \(16\sum_{i=0}^t\binom bi\le2^b\) gives \(b=7,10,13\) respectively for \(t=1,2,3\), all attained. The state partitions the classes by discrepancy count. A test keeps each class in its layer or moves it up one layer; its remaining-answer-string weight is \(\sum_e |S_e|\sum_{i=0}^{t-e}\binom qi\) when \(q\) reads remain. Prune only when weight exceeds the number of available transcripts. The constructive search below needs 111, 636, 3470 memoized branch states with the specified search order. In an independent walk through the constructed trees for \(t=2,3\), all 665 and 3490 terminal class/error paths respectively decoded correctly without repeating an index.

## Why a 15-bank at length 16 is a rigid object

Any 15-bank correcting one error on 2048 classes is a binary perfect radius-one code. If \(B\) is its codeword indicator, \(B*1_{\{0,e_1,\dots,e_{15}\}}\) is constant. The radius-one kernel has Walsh eigenvalue \(16-2|S|\) on character \(S\). Therefore the Walsh support of \(B\) is contained in weights **0 and 8**, and this is also sufficient for a perfect packing for a multiset of 2048 projected words (convolution is then identically one and forbids repeated words automatically). Every 15-bank must in particular be balanced at every nonempty subset of columns other than subsets of size eight. This gives a sharper pruning criterion than the pair-distance test.

There are 294 balanced physical columns, or 156 types up to complement. An orthogonality search yielded the following 13 coordinates with the required Walsh spectral support on their projection: \(16,47,8,144,116,42,306,374,372,44,52,6,14\). Exactly checking all available columns, it has **no** fourteenth coordinate satisfying the necessary spectrum condition. Thus large prefixes of the orthogonality search do not in general extend, and this is not a claimed exclusion of length 15. The independent 16-read upper bank remains in force.

## Reproducible core

Python with NumPy and SciPy for the exact dual proposals. The adaptive part uses only integer operations. No coefficient from the LP output is used without the integer inequality check.

~~~python
import numpy as np
from scipy.optimize import linprog
from collections import defaultdict
from functools import lru_cache
from math import comb

def columns(d):
    N=2*d
    def mul(a,b):
        z=[0]*d
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                z[(i+j)%d]+=x*y*(1 if i+j<d else -1)
        return [v%4 for v in z]
    T=[0]*(d*N); seen=set(); reps=[]
    for x in range(1<<d):
        if x in seen: continue
        v=x
        while v not in seen:
            seen.add(v);v=((v<<1)&((1<<d)-1))|((v>>(d-1))^1)
        u=len(reps);reps.append(x)
        p=[1-2*(x>>i&1) for i in range(d)]
        A=[(v-(p[i-1] if i else -p[-1]))//2 for i,v in enumerate(p)]
        AP=A;AA=mul(A,A)
        for e in range(1,N,2):
            z=[0]*d
            for i,v in enumerate(A):
                j=(-e*i)%N;z[j%d]=v if j<d else -v
            z=mul(z,AP);AP=mul(AP,AA)
            for h in range(N):
                total=sum(z);b=total%2;T[(e-1)*d+h]|=b<<u
                x0=z[0]-b-(total-b)//2;z[0]=x0%4
                for j in range(1,d): x0+=z[j];z[j]=x0%4
    return T,reps

C,R=columns(8); n=len(R); full=(1<<n)-1
Q=defaultdict(list)
for j,c in enumerate(C):
    q=c^full if c&1 else c
    if q:Q[q].append(j)
A=list(Q); cap=tuple(map(len,Q.values()))
assert n==16 and len(A)==29 and sum(cap)==66
P=list((i,j) for i in range(n) for j in range(i))
D=np.array([[(m>>i^m>>j)&1 for m in A] for i,j in P],dtype=np.int64)
M=10**8
for distance,budget in ((3,6),(5,11),(7,15),(9,20),(11,24)):
    stack=[(np.zeros(len(A),dtype=np.int64),np.array(cap))]
    leaves=0
    while stack:
        l,u=stack.pop()
        LP=linprog([1]*len(A)+[1000],A_ub=-np.column_stack([D,np.ones(len(P))]),
                   b_ub=[-distance]*len(P),bounds=list(zip(l,u))+[(0,distance)],method="highs")
        assert LP.success
        y=np.maximum(0,np.rint(-LP.ineqlin.marginals*M)).astype(np.int64)
        z=M-D.T@y
        bound=distance*sum(y)+sum(np.minimum(l*z,u*z))
        if bound>budget*M:leaves+=1;continue
        v=LP.x[:-1];frac=np.minimum(v-np.floor(v),np.ceil(v)-v)
        j=int(np.argmax(frac)); b=int(np.floor(v[j]))
        assert frac[j]>1e-7 and l[j]<=b<u[j]
        U=u.copy();L=l.copy();U[j]=b;L[j]=b+1
        stack.extend([(l,U),(L,u)])
    print("fixed lower certificate",distance,budget,leaves)

def tree_for(t,B):
    V=[[sum(comb(q,j) for j in range(min(e,q)+1)) for e in range(t+1)]
       for q in range(B+1)]
    def weight(S,q):return sum(s.bit_count()*V[q][t-e] for e,s in enumerate(S))
    def split(S,z):
        F=full^z
        return (tuple((s&F)|((S[e-1]&z) if e else 0) for e,s in enumerate(S)),
                tuple((s&z)|((S[e-1]&F) if e else 0) for e,s in enumerate(S)))
    @lru_cache(None)
    def search(S,q,U):
        union=0
        for s in S:union|=s
        if union.bit_count()<=1:return ("leaf",union.bit_length()-1)
        if not q or weight(S,q)>1<<q:return None
        options=[]
        for j,z in enumerate(A):
            if not U[j] or not (z&union) or not ((full^z)&union):continue
            L,R=split(S,z);a,b=weight(L,q-1),weight(R,q-1)
            if max(a,b)<=1<<(q-1):options.append((max(a,b),j,a,b,L,R))
        for _,j,a,b,L,R in sorted(options):
            U2=list(U);U2[j]-=1;U2=tuple(U2)
            if a>b:
                left=search(L,q-1,U2);right=search(R,q-1,U2) if left else None
            else:
                right=search(R,q-1,U2);left=search(L,q-1,U2) if right else None
            if left and right:return (Q[A[j]][cap[j]-U[j]],left,right)
        return None
    return search((full,)+(0,)*t,B,cap)

for t,B in ((1,7),(2,10),(3,13)):
    U=tree_for(t,B);assert U
    def replay(u,node,used,errors):
        if node[0]=="leaf":assert node[1]==u;return
        j,left,right=node;assert j not in used and len(used)<B
        z=(C[j]>>u^C[j])&1;child=(left,right)
        replay(u,child[z],used|{j},errors)
        if errors<t:replay(u,child[z^1],used|{j},errors+1)
    for u in range(n):replay(u,U,set(),0)
    print("adaptive certificate",t,B)
~~~

Three archive sources: [super-orthogonality](https://github.com/eliottcassidy2000/math/commit/a0a4089c6258c619e4985f113c534d56d17d521c) treats visible symmetry as a Walsh support rule; the [metagraph Delsarte calculation](https://github.com/eliottcassidy2000/math/commit/32396d625e70cee32e583b180fff0910d54af05a) treats geometric codes via character constraints; [the cube's missing cut](https://github.com/eliottcassidy2000/math/commit/d85f065c7111c2745b677c009e62ec96e40f63e7) is a model for a missing read that becomes visible only after enforcing all overlaps.
