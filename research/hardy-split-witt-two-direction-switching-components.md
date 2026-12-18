# Exact two-direction contact counts from switching components

Fix **one arbitrary full parity shore** A in a dyadic n-cube and permit only two distinct contact directions i,j in the opposite shore. Define a graph on A: connect x,y if their difference has weight four and includes both i,j. If its component sizes are s_1,…,s_c, the exact number of opposite shores with k contacts in direction j is
```
[t^k] product_(r=1..c) (1+t^(s_r)).
```
Each connected component can switch once or stay; all configurations and multiplicities are exact even when A is nonlinear. This is a two-direction restriction, not a general histogram formula.

## Necessity and sufficiency

The perfect matching is already determined by the two shores. For each x∈A, take its contact child to be x+e_i or x+e_j. Distinct parents cannot have the same child since they differ in at least four bits. Let S be the set choosing j. Same-choice parent distances do not change. Across different choices, flipping the extra two-coordinate difference e_i+e_j can create a forbidden child distance two exactly when the original parents differ in four bits including both i,j. Hence S must be constant on each graph component, and that is sufficient for the chosen opposite shore to attain distance four and full size. Different choices cannot give the same opposite shore, since x has a unique contact in any such shore.

The graph has degree n/2−1: for any third coordinate k the odd word at distance three from x obtained by toggling i,j,k has exactly one neighbor in A. That neighbor is a distance-four code word obtained by toggling a fourth coordinate l; k,l are paired and together account for one edge. It is bipartite because every edge toggles bit i. From the [sharp universal direction gap](https://github.com/eliottcassidy2000/math/blob/544b669031bacb555bdb0b20271e1e47d5728c27/research/hardy-split-witt-saturated-direction-gap-and-rigidity.md), each component has at least 2^(n/2−1) vertices if more than one component exists: switch only that component. For a linear extended Hamming shore all these sizes equal the minimum, by the [explicit difference-pair subgroup](https://github.com/eliottcassidy2000/math/blob/d5f5d68bb57a37d2ae7a146b1cd779afbe18d460/research/riemann-split-witt-saturated-linear-directions-and-nonlinear-switches.md).

## Nonlinear 16-cube changes the multiplicities even when the loads agree

Use the standard even Hamming shore H on labels 0,…,15. Replace the component at zero for directions 0,1 by its translate under e_0+e_1 to obtain A. Exhausting all 120 unordered allowed direction pairs gives:
- The eight pairs {x,x xor 1} have sixteen components of size 128.
- The remaining 112 pairs have eight components of size 128 and two of size 512.

Thus for both cases every multiple of 128 between 0 and 2048 is an allowed load. But the **balanced** 1024/1024 split has 12,870 opposite shores for one of the eight parallel pairs and only 142 for any other pair. The polynomials in units of 128 are (1+t)^16 and (1+t)^8(1+t^4)^2, with respective middle coefficients binom(16,8) and 2+2binom(8,4).

Exact replay:
```python
from itertools import combinations
from functools import reduce
from operator import xor
from collections import Counter
n=16
H={x for x in range(1<<n) if not x.bit_count()%2
   and reduce(xor,(i for i in range(n) if (x>>i)&1),0)==0}
J={sum(3<<(2*i) for i in range(8) if (b>>i)&1)
   for b in range(256) if not b.bit_count()%2}
assert len(H)==2048 and len(J)==128 and J<=H
A=(H-J)|{x^3 for x in J}
def comps(A,i,j):
    flips=[(1<<i)^(1<<j)^(1<<k)^(1<<l)
           for k,l in combinations([k for k in range(n) if k not in (i,j)],2)]
    unseen=set(A); sizes=[]
    while unseen:
        x=unseen.pop(); stack=[x]; size=0
        while stack:
            x=stack.pop(); size+=1
            for d in flips:
                y=x^d
                if y in unseen:
                    unseen.remove(y); stack.append(y)
        sizes.append(size)
    return tuple(sorted(sizes))
PS=list(combinations(range(n),2))
assert Counter(comps(H,i,j) for i,j in PS)=={(128,)*16:120}
assert all(comps(A,i,j)==((128,)*16 if i^j==1 else (128,)*8+(512,)*2)
           for i,j in PS)
```
This is the same count-versus-reconstruction distinction that appears in the [named routing cycle test](https://github.com/eliottcassidy2000/abstract-structures/blob/377fdf4650db1f6c85b15e9a6a7c2a0a33e68bed/abstract-concepts/split-witt-doubling-named-contact-routing-cycle-space.md): a feasible load does not identify the physical assignments. No unrestricted larger-cube frontier or arithmetic gluing is implied.
