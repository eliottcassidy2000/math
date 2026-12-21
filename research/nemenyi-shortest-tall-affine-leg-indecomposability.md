# The two affine legs of the shortest tall residual cannot split

Take p≥5, (e,T)=(3,4), and let the seed be rung zero. The [complete-rung calculation](https://github.com/eliottcassidy2000/math/blob/21d1a77774443c354e5d104d36eafcb9e0107de9/research/hardy-shortest-tall-rotation-first-complete-rung-seven.md) identifies the first complete rung as seven. Here is a shorter factor-separation check, valid on both sides of the seventh step, plus the exact sixth outer group.

Use the [residual carry model](https://github.com/eliottcassidy2000/math/blob/3218af6a1835d4fdfc5d5ca22ac245907c5e131e/research/automorphism-tower-shortest-tall-carry-outer-agl3.md) and Hardy's notation. Write k=F_p, F=AGL₂(k), E=AGL₃(k), D=k×. For U either the scalar-only bank k³ or zero, the residual K(U) has intrinsic largest abelian normal subgroup
```
N = sl₃(k) ⊕ M ⊕ U ⊕ W,
M = W_F ⊗ k³,     W = (k³)*.
```
Here W_F is the natural three-dimensional affine module of F, and K(U)/N=F×E×D. F acts on the first tensor factor of M, the linear quotient of E on the second, and D fixes M. On W only the dual linear E-action and scalar D-action are present. These are the actual conjugation actions from the existing calculation.

**Claim. Both K(k³) and K(0) are directly indecomposable.** Suppose K(U)=L₁×L₂. The product of the projections of N into the two factors is an abelian normal subgroup containing N, hence equals N by maximality. Thus N splits across the factors and the induced direct product modulo N descends further to a direct product modulo the center D of that quotient. The resulting centerless quotient F×E has two nonisomorphic directly indecomposable factors, necessarily allocated whole to one side or the other. For this last fact, the projections of complementary factors to F (or E) are commuting normal subgroups with full product; their intersection is central and therefore trivial. The affine group in each dimension is directly indecomposable because every nontrivial normal subgroup meets its translation module and that module is irreducible.

Suppose F and E are allocated to different sides. Choose a lift g in the F side of the affine linear motion −I₂ and a lift h in the E side of linear scalar tI₃ with t≠1. Their quotient images can include D-coordinates, but D is trivial on M. On vectors with only the upper two source coordinates in W_F, the iterated conjugation difference is
```
(g−1)(h−1)|_(k²⊗k³) = −2(t−1) I ≠ 0.
```
In a direct product the same iterated difference is zero on N: the first difference lives entirely in the summand corresponding to the first motion, on which the other side acts trivially. This contradiction puts F and E on the same side, say L₁. The proof uses a mixed action on one marked tensor, not just the separate group orders.

The image of L₂ in F×E×D therefore lies in D. The E commutator subgroup acts nontrivially on W, and its motions have lifts in L₁ with trivial D-component (take commutators of lifts). Since W is irreducible under the linear SL₃, the differences of these motions span W. Thus [L₁,W]=W and W lies in L₁. Now L₂ must centralize W. Its projected scalar in D is consequently trivial because D acts faithfully on W. This puts L₂ inside the abelian N. An abelian direct factor would be central in K(U), whose center is trivial. Hence L₂=1.

## Exact order step and stopping group

The existing calculation gives Aut K(k³)=AGL₃(k)×K(0) and Aut K(0)=K(0). The two old complete companions J and A=AGL₂(Z/p²) are directly indecomposable. Neither residual is isomorphic to J, which has its much larger projective simple type; nor to A, since the residual has the extra simple composition factor PSL₃(k). The residual K(0) is not AGL₃(k), since it also has the PSL₂(k) composition factor from F. This justifies separation at both rungs without enumerating candidate affine direct factors, and independently closes the factor issue in the [seventh affine reduction](https://github.com/eliottcassidy2000/math/blob/41eaf6b11b44424b983ba49e8a778eaa6aa9f1a7/research/euler-tall-seventh-affine-factor-conditional-reducer.md).

Changing basis on U and fixing W gives GL₃(k) inside Out(K(k³)): any inner map doing this projects to D, and fixing W forces its scalar to be 1. Conversely the exact Aut calculation has size |K(k³)|·|GL₃(k)| because |K(k³)|=p³|K(0)|, so this is the **entire** outer group. The same holds for the actual sixth group after separating J and A. In particular
```
Out(G₆) ≅ GL₃(F_p),    |G₇|/|G₆|=|GL₃(F_p)|,
G₇ ≅ J × AGL₂(Z/p²) × AGL₃(F_p) × K(0),
```
with four pairwise nonisomorphic directly indecomposable complete factors. This verifies the earliest complete rung seven, not merely a centerless bound. The conclusion uses the shortest tall carry model and does not cover T>4 or e>3.
