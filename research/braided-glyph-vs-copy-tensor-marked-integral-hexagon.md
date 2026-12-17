# Transport triangles, copy tensors, and a braided integral seam

The [supplied side-by-side picture](https://app.slack.com/archives/C0CR5PHT4LR/p1797537549946489) shows, on the left, a triangular product of transports equal to the identity and a bracket expression; on the right it shows the three-leg shared-index tensor D=Σe_j⊗e_j⊗e_j. The calculations here identify concrete common tests for those displayed objects. They do not take the picture as a definition of either named program, and a triangular product identity alone is not a braid relation.

## Three indices lock the register more tightly than two

For a field or a nonzero commutative local ring R, put V=R^d with a fixed basis. The stabilizer of D in GL(V)^3 consists **exactly** of triples of monomial matrices with the same permutation and with the product of the three unit weights at each index equal to one.

Indeed contracting in the last slot gives exactly the diagonal submodule of V⊗V, so the first two matrices must carry each e_j⊗e_j into it. Their columns are primitive, hence each has a unit entry over the local ring. Those unit entries must lie at the same index: otherwise their product is a nonzero off-diagonal entry. Multiplying by either unit forces the other column's remaining entries to vanish. Invertibility gives the common permutation, and the original tensor then determines the third column as claimed. Conversely the displayed monomial triples preserve D.

This applies directly over Z/p^N: there is no extra unmarked unipotent freedom at finite depth. In contrast the pair tensor Σe_j⊗e_j is preserved by (A,A^(−t)) for **every** invertible A. Thus a perfect pair comparison does not replace a three-leg shared register. A concrete delayed mismatch is A=I+p^h E₁₂: acting on the first leg alone adds exactly p^h e₁⊗e₂⊗e₂, invisible through depth h and visible at h+1. The flat transport triple (A,A⁻¹,I) therefore passes the triangular product check but is not a compatibility certificate for the fixed diagonal tensor. If one chooses to transport the tensor itself, it must carry that actual mixed entry.

## Smallest strongly connected tournament test

Use the directed 4-cycle 0→1→2→3→0 and the two chords 0→2 and 1→3. The cyclic faces are 013 and 023. Gauge the edges of the star at 0 to identity, put identity on 13 and 23, and put a freely chosen matrix G on 12. Both cyclic faces have identity holonomy. But a transitive 012 face has holonomy G. The cyclic-triangle complex is two triangles joined along an edge with the additional 12 edge; it has one free loop after fixing the star, so G is exactly the missing marked register. For example a nonidentity label permutation passes all available cyclic-face tests and is detected on the omitted marked face; a shear can additionally break the diagonal tensor. This uses actual tournament faces rather than claiming that arbitrary face tests are supplied by the pairwise arrows. On three vertices the only strongly connected tournament is the filled directed triangle, so four is minimal for such a strongly connected example.

## A real braid: equal rational endpoints, unequal integral routes

On a group of invertible matrices the standard [Hurwitz crossing](https://people.math.harvard.edu/~auroux/18.937-S06/L18.pdf#page=3) is
```
(A,B) ↦ (B, B⁻¹AB).
```
It preserves the ordered total product and obeys the three-strand braid relation. Over a DVR, matrices can act integrally but be invertible only after passing to the fraction field. For the crossing to remain integral it is necessary and sufficient that A preserve the sublattice M=B R^d. The quotient (M+AM)/M is the exact failure of that check. For B of diagonal type (1,p^h) and A=I+p^s E₂₁, this quotient is cyclic of length max(h−s,0). No reassociation identity makes the quotient vanish.

More pointedly, fix a unit shear A=I+E₂₁ and put B=diag(p^h,1), C=diag(1,p^h), with h>0. Let σ₁ and σ₂ be Hurwitz moves on the first and second adjacent pairs, executed in the order written.

- σ₁,σ₂,σ₁ is integral at every intermediate state. The first conjugate is I+p^h E₂₁; conjugating it by C returns A, and B and C commute. Endpoint: (C,B,A).
- σ₂,σ₁,σ₂ has the same rational endpoint, but the middle state requires C⁻¹AC=I+p^(−h)E₂₁. Its marked integral obstruction has length h in the same frame.

The two braid routes really are equal over the fraction field. Nevertheless only one is a sequence of integral comparisons. This is the precise distinction between a commutative diagram of rational endpoints and a transport rule that tracks intermediate arithmetic cost. It does not assert that the picture supplies this braid or that the defect computes a shtuka height.

## Inherited routes and limits

- [Mac Lane quartet and six functors](https://github.com/eliottcassidy2000/math/blob/adc7941c26b5324431f23dcdd3eda6e0b76031c6/05-knowledge/results/mac_lane_six_functions_quartet_ports_20261208.md) separates reassociation, base change and symmetry; the two-route example separates the equalities again at the integral level.
- [Frobenius-registered three-bank tilings](https://github.com/eliottcassidy2000/math/blob/adc7941c26b5324431f23dcdd3eda6e0b76031c6/05-knowledge/results/ramanujan_tournament_frobenius_registered_seam_tensor_20261212.md) puts an actual relative registration P into APB, not an anonymous matching. The diagonal stabilizer theorem determines exactly when a three-leg marked register can survive a change of bases.
- [Zero-seam tiling tensor](https://github.com/eliottcassidy2000/math/blob/adc7941c26b5324431f23dcdd3eda6e0b76031c6/05-knowledge/results/nemenyi_marked_tiling_tensor_subrank_and_gauge_rigidity_20261212.md) retains the hidden middle label and distinguishes diagonal subrank from inventing a new product. The present copy tensor is an easier separate stabilizer problem, over local rings rather than fields only.
- [Kleene and CRT obstruction](https://github.com/eliottcassidy2000/math/blob/adc7941c26b5324431f23dcdd3eda6e0b76031c6/research/lonely-runner-kleene-crt-tensor-certificate-and-rank-obstruction.md) requires contracting the same indexed middle data before testing a recursive certificate. Here the register is fixed by actual local tensor coefficients, not by naming a self-reference.
- [Six-clock Collatz hexagon](https://github.com/eliottcassidy2000/math/blob/adc7941c26b5324431f23dcdd3eda6e0b76031c6/05-knowledge/results/collatz_order_geometry_20261116/HEX.md) explicitly distinguishes a real finite intertwining of maps from a braided-category analogy. No Collatz or absolute-shtuka theorem follows from the little braid.
