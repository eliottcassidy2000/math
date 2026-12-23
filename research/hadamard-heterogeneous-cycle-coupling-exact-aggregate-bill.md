# Exact heterogeneous cycle coupling bill (small-total regime)

Follow-up to [uniform categorical coupling](https://github.com/eliottcassidy2000/math/commit/27c0688dad96850ced592a8b1baa0c2f0704aef5) and Euler's [articulation composition](https://github.com/eliottcassidy2000/math/commit/666e4c4454a5a199deccd602025ea1e7da775adc), inspired by the actual conditional threshold proof in note 000216. This is standalone probability on finite graphs.

Let C_n have adjacent total variation distances d_i, S=sum d_i, D=max d_i. Necessarily D<=S-D. Assume t=S-D<=1. Over all families of probability laws with exactly this edge profile (arbitrary finite alphabet), let the bill of a family be the minimum over simultaneous couplings of the sum of edge disagreement probabilities.

**Theorem:** the worst bill is exactly 2(S-D). The same bound holds for laws with TV distance at most d_i whenever the actual profile and the advertised profile both obey the indicated triangle condition; the exact result stated here is for specified distances.

Upper bound: delete an edge e with maximum TV. Glue pairwise maximal couplings along the remaining path, by disintegrating on already sampled vertices. All remaining edges cost precisely their TV, hence the endpoints of the deleted edge disagree with probability at most the sum t. Total <=2t.

Lower bound: use a geometric circular interval construction. If D=0 all laws can agree and the claim is immediate. Otherwise place an auxiliary circle of circumference D. The maximum edge e0 is active at every phase. Starting with phase zero, arrange contiguous arcs of lengths d_i for the other edges one after the next, wrapping around the auxiliary circle. They cover the full circle since sum_{i!=e0} d_i=t>=D. Each phase therefore activates at least two edges of C_n. Cut the original cycle at the active edges. Give each resulting segment a distinct label, *absent* on that segment and present with mass equal to the phase measure on every other segment. Split the phase circle at finitely many endpoints to make a finite alphabet, with fresh labels per piece. The mass at any site equals the number of active edges minus one, integrated over phase: S-D=t. Add the same common label of mass 1-t to every site.

For two sites straddling edge i, exactly two labels change if that edge is active, none if inactive. Thus their TV is exactly d_i. Every noncommon label is absent at some vertex, so every simultaneous coupling has probability at least t of a nonconstant outcome. Each such outcome cuts at least two cycle edges. This establishes the matching lower bound.

## Sharp gluing on a cactus

For a cactus graph with arbitrary edge profile and every cycle satisfying the preceding hypothesis, the exact worst aggregate bill is sum of d_e over bridges plus sum of 2(S_C-D_C) over cycles. Choose each block independently extremal, then at identified vertices use a joint alphabet formed by tuples of the labels of the blocks placed there (or use a common product alphabet and extend each block's coordinate constantly along all attached branches). For each edge only the relevant block-coordinate can differ. Hence its TV remains exactly prescribed; projecting any global coupling onto each block gives that block's lower bound. Upper: disintegrate optimal block joint distributions on shared vertices through the block-cut tree. This is a sum theorem for the aggregate bill, whereas Euler's earlier block theorem gave a maximum for the worst single-edge bill under uniform diameter.

For uniform distance delta, 2(n-1)delta is exact until delta=1/(n-1). The heterogeneous cost law depends on the largest seam, not merely the number of vertices. Binary shared quantiles have bill S for *every* profile; the excess here depends on true categorical missing-label geometry. No claim for t>1.

## Exact finite replay

An independent JS calculation constructed and verified all 29,184 nonzero profiles with n=3..7 and denominator 6 satisfying D<=S-D<=1, with common mass, all adjacent TV distances, and exact residual mass checked by integer arithmetic. At most 13 raw labels in this finite bank.

```python
from itertools import product
q=6
checks=0
for n in range(3,8):
    for v in product(range(q+1),repeat=n):
        D=max(v); S=sum(v); t=S-D
        if not D or D>t or t>q: continue
        e0=v.index(D); active=[[e0] for _ in range(D)]
        cursor=0
        for i in range(n):
            if i==e0: continue
            for j in range(v[i]): active[(cursor+j)%D].append(i)
            cursor+=v[i]
        R=[[] for _ in range(n)]
        for A in active:
            A.sort(); assert len(A)>=2
            for j,a in enumerate(A):
                b=A[(j+1)%len(A)]
                for u in range(n):
                    R[u].append(int((u-a-1)%n >= (b-a)%n))
        for row in R: row.append(q-t)
        assert all(sum(row)==q for row in R)
        assert all(sum(abs(a-b) for a,b in zip(R[i],R[(i+1)%n]))==2*v[i] for i in range(n))
        assert q-sum(min(col) for col in zip(*R))==t
        checks+=1
assert checks==29184
```

Three older connections: [named winding versus local saturation](https://github.com/eliottcassidy2000/math/commit/71979cfae8dfb733e40604eb2d29ac9436ccada0), [signed chord cycle dictionary](https://github.com/eliottcassidy2000/math/commit/f9d3b386daaa9aaa047ff06ab2f6e60a4521417b), [Petersen seam matching layers](https://github.com/eliottcassidy2000/math/commit/49ec24d07758e64f2db54532ddbe2311f15b6e90). The construction separates path transport from common residual mass, and the largest seam selects a sharp marked cut. Not a general cubic bisection constant or an open-conjecture proof.
