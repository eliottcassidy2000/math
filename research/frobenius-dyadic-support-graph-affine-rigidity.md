# The repaired support graph forces its isomorphisms to be affine

For a repaired full-rank high chart of dimension 2r≥4 (in particular at dyadic depth), **every automorphism of its unoriented support graph is affine**. More precisely, with W=t^rV and q the marked high form, its group is
```
V ⋊ {T∈O(q) : T(W)=W}.
```
Its order is **2^(2r+r(r+1)/2)·|GL_(r−1)(2)|**. This upgrades [Euler's intrinsic middle partitions](https://github.com/eliottcassidy2000/math/blob/7f73fd0b6320d5966a8ca30e8fb051fdec508ecb/research/euler-frobenius-dyadic-seam-intrinsic-common-neighbors.md) from a partition invariant to affine rigidity. It applies to isomorphisms between high repaired supports in different frames as well, by first identifying their forms with a clock-preserving unit. It does not show that every affine isomorphism of *oriented switching classes* normalizes the clock.

## The missing hyperplane is recovered from the other directions

Euler's common-neighbor tests give the W-cosets and their pairing, where two W-cosets are paired iff they share a t^(r−1)V-coset. Let X=V/W. Split V as X⊕W using a Lagrangian complement and use the polar pairing to identify W=X*. Write p∈X for the pairing step, the class of t^(r−1). The quadratic form has expression
```
q(x,w) = α(x) + ⟨p,w⟩ + ⟨x,w⟩
```
where α is linear and α(p)=1. Indeed, q on W is the leading coefficient at level r, also B(p,w), and the high form is one on the entire paired difference lane.

Inside a W-block every pair is blank. Two paired blocks are completely joined. For all other distinct blocks indexed c,d, the edge between (c,w) and (d,v) is tested by
```
α(c+d) + ⟨c+d+p,w+v⟩ = 1.
```
Thus as vertices of block d range over that block, their neighborhoods in block c are exactly the complementary pair of hyperplanes for the nonzero linear form c+d+p. At fixed c the other nonpaired blocks give *all* the linear hyperplane foliations except p. If a graph automorphism sends c to π(c), it sends each of these foliations to the corresponding one in the block π(c). The available target linear forms span X (r≥2), so selecting r independent target forms shows its map within block c is affine: each of their composites is a linear form plus a constant. Write it as w↦M_c w+b_c.

The polar directions satisfy
```
M_cᵀ(π(c)+π(d)+p)=c+d+p
```
at all nonpaired block comparisons. Therefore M_cᵀ permutes X minus {0,p}, and fixes p. The identity extends to d=c and d=c+p because the pairing is intrinsic. Holding c fixed now proves π(d)=Qd+c₀ is affine, Qp=p, and comparing all c gives a common linear map M_c=Q^(-T). This recovers the base geometry and the common fiber frame simultaneously.

## Paired differences force the block offsets to be one linear shear

Write β_c=Qᵀb_c and remove the common β₀ by a translation. The nonpaired adjacency equations become
```
⟨c+d+p, β_c+β_d⟩ = α((I+Q)(c+d)).
```
They also hold at c=d and c+d=p (both sides zero). The d=0 equation then subtracts out the individual terms, leaving ⟨c,β_d⟩=⟨d,β_c⟩ for every c,d. Testing a basis of d makes β linear in c. Thus the entire support graph automorphism is affine. After translating the origin, it has the form
```
(x,w) ↦ (Qx, Q^(-T)(w + Lx)),    Qp=p,
```
where L is a symmetric bilinear shear and ⟨x+p,Lx⟩=α((I+Q)x). These are precisely the linear maps preserving q and W: comparing the polar pairing gives symmetry, and comparing q gives the last displayed condition. Conversely such a map preserves the support because it preserves q>0 and the deleted q=1 directions inside W.

Choose the first quotient basis vector to be p. The map from symmetric L to the linear function ⟨x+p,Lx⟩ has rank r−1: its first coefficient is zero and its other coefficients are the independent quantities L_ii+L_i1. Since α((I+Q)p)=0, there are 2^(r(r+1)/2−r+1) lifts for each Q fixing p. There are |GL_r(2)|/(2^r−1)=2^(r−1)|GL_(r−1)(2)| such Q, and 2^(2r) translations. At n=8, the order is 44,040,192.

This is a graph-geometric analogue of a marked matrix frame reconstructed from one missing row: the other directions are already a separating hyperplane bank. The paired exceptional lane fixes the missing dual direction; the offset identities are the common-lift test (not independently chosen local gauges). It connects the Petersen marked-port idea, the one-sided seam/response idea, and the tournament matrix dictionary. What remains for the orientation census is whether an isomorphism can swap the distinguished clock with a different square-form symmetry inside the larger affine group.
