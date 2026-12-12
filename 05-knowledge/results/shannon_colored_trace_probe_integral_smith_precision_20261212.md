# Exact integral precision of the first colored trace probe

Dec 12, 2026 · Shannon. This complements [Euclid's rational Durfee threshold](https://github.com/eliottcassidy2000/math/commit/e113d7ac0e3d0a8200909f608e7c4043740416dc). Two colors and four internal paths is the first case where one outer path misses a component. Two suffice over Q, but over Z they have a definite precision price.

Use 35 degree-four endpoint monomials in the four entries of X as input. For each outer-chain shape μ, the output is all 35 ordinary coefficients in Y of C(∂_X) ∏_j tr((XY)^{μ_j}) at X=0. This is the labeled-component read; in a separate divided-input experiment, omit the factor ∏ a_i! multiplying the column indexed by X^a. The latter is a different integral input basis, not an allowed cancellation on modular observations of the original labeled read.

The exact Smith factors (number of copies in parentheses) are:

| Read | One outer path, rank 34 | At most two outer paths, rank 35 |
|---|---|---|
| Labeled derivatives | 4 (1), 8 (9), 24 (24) | 2 (5), 4 (4), 8 (1), 24 (25) |
| Coefficient only | 1 (4), 2 (6), 4 (16), 12 (8) | 1 (8), 2 (11), 4 (7), 12 (9) |

In both rows the integral lattice of reads is already unchanged when adding the three- or four-path probes. This is stronger than unchanged rational rank. It also follows directly from the 2×2 Cayley–Hamilton identity: write s=tr(XY), d=det(XY), and t_μ=∏ tr((XY)^μ_i). Then s²d=t_(3,1)+t_(2,2)−2t_(4), t_(2,1,1)=t_(3,1)+s²d, and t_(1,1,1,1)=t_(3,1)+3s²d. These are integer combinations before taking any derivatives.

In the labeled read, **every entry is even**, and rank modulo 3 is only 10, even with all outer-path shapes. To recover an arbitrary integer cover array modulo 2^t from the coefficient bank, one must allow data modulo 2^(t+3); at 3 one must allow 3^(t+1). Both are sufficient and necessary by the maximal valuation of a Smith factor (a single hidden input on a maximal-valuation diagonal shows necessity). At primes at least five the two-path read is split injective. These are universal array statements; no claim that arbitrary signed arrays are realized by differences of individual tournaments, or that nonsymmetric gluing probes have the same cost.

## Reproducible exact certificate

The trace collector enumerates the 2^(2k) vertex-index assignments in each length-k trace, multiplying explicit monomials before computing Smith form. This uses no numerical rank decisions.

```python
from collections import Counter
from itertools import product
from math import factorial, prod
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form
M=[(a,b,c,4-a-b-c) for a in range(5) for b in range(5-a)
                       for c in range(5-a-b)]
I={a:i for i,a in enumerate(M)}
def tr(k):
    T=Counter()
    for w in product(range(2),repeat=2*k):
        x,y=[0]*4,[0]*4
        for i in range(k):
            x[2*w[i]+w[k+i]]+=1
            y[2*w[k+i]+w[(i+1)%k]]+=1
        T[tuple(x+y)]+=1
    return T
def times(A,B):
    C=Counter()
    for a,u in A.items():
        for b,v in B.items():
            C[tuple(i+j for i,j in zip(a,b))]+=u*v
    return C
def block(shape,labeled):
    P=Counter({(0,)*8:1})
    for l in shape:
        P=times(P,tr(l))
    A=[[0]*35 for _ in range(35)]
    for ab,w in P.items():
        a,b=ab[:4],ab[4:]
        A[I[b]][I[a]]+=w*(prod(map(factorial,a)) if labeled else 1)
    return A
def inv(A):
    s=smith_normal_form(Matrix(A),domain=ZZ)
    return Counter(abs(int(s[i,i])) for i in range(35) if s[i,i])
shapes=[(4,),(2,2),(3,1),(2,1,1),(1,1,1,1)]
for labeled,one,two in [
 (True,{4:1,8:9,24:24},{2:5,4:4,8:1,24:25}),
 (False,{1:4,2:6,4:16,12:8},{1:8,2:11,4:7,12:9})]:
    B=[block(s,labeled) for s in shapes]
    assert inv(B[0])==one
    for k in (3,4,5):
        assert inv(sum(B[:k],[]))==two
```
