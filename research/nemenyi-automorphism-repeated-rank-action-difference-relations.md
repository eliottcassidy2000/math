# One bank vector determines the full center action in the repeated-rank lift test

Use the [corrected full-center calculation](./automorphism-tower-kernel-full-center-and-characteristic-x-seam.md) for the normalized pair (η,d) in the [repeated-GL5 exhaustion](./automorphism-tower-envelope-restores-active-gl5-exhaustion.md). Put G=M₁, E=j₁(C), Z=ker j₁. The kernel Z has rank seven at the indicated step; its fixed plane W has rank two. Let L₀ be the joint kernel of the actions of G on Z and E. For a nonzero old bank vector v∈V the L₀ displacements of a lift of v span Z, by the corrected calculation. Fix such a v once (m≥1).

**Deterministic reconstruction.** For η∈Aut(G) first require η(E)=E and η(L₀)=L₀. Write d_E=η|E. Choose generators s₁,…,sᵣ for L₀ and lifts c,c′ in C of v,d_E(v), respectively. Form named column banks in Z
```
A[i] = (sᵢ−1)c,     A′[i] = (η(sᵢ)−1)c′.
```
They do not depend on the choices of lifts. The first bank spans Z. A necessary condition is equal nullspaces of A and A′, and on passing that test the only possible center action is the map d_Z carrying A[i] to A′[i]. In particular seven preselected source columns suffice to reconstruct the candidate d_Z; every other column is a check, not another unknown. A relation rejection uses at most eight columns, and a loss of target rank is witnessed on the seven source basis columns. No search over center basis changes is needed.

To complete the exact test, check that the resulting d_Z intertwines the actions on Z for generators of G, and insert this d_Z and d_E into the linear module-extension equation from the corrected calculation. These tests together are necessary and sufficient, with exactly 2^(2m+2) full lifts whenever they pass. The rank-one X seam can still give an early rejection: η|E must fix x , and the reconstructed map on Z must fix z.

## Proof

For t∈L₀, the displacement t(c)−c lies in Z and does not change if c is shifted by Z. Moreover, t fixes Z, so displacements of group products add. Consequently any generating bank for L₀ computes its full displacement span, and the choice of v makes that span Z. A compatible d maps each named source column to the corresponding named target column. Conversely, equal nullspaces give an isomorphism on the two column spaces, each then of rank seven. Seven basis columns determine that isomorphism. Expressing any further column in the basis gives a relation on at most eight columns, and comparison of the target relation is exactly the residual nullspace test after verifying target basis rank. This step reconstructs only the center action. The remaining intertwining and extension tests then give the stated equivalence; their free-lift count is the identity fiber in the corrected calculation.

The order of the columns matters. Even when both banks have full rank and the same multiset of columns, they can have different relations: in dimension two take (e₁,e₁,e₂) versus (e₁,e₂,e₁). The two repeated columns carry different names. The computation therefore uses the full named displacements, not their rank alone.

This is a reduction for fixed η. It does not compute the stabilizer in Aut(G) or prove a tower recurrence.
