# The mixed fourth-step normalizer preserves the fifth output line

In the [mixed 5–11 timer](https://github.com/eliottcassidy2000/math/blob/f626826f3463661a3b8ac45983c3e985e818519f/research/heraclitus-parallel-5-11-timers-cross-shear-splits-then-rank-two.md), let H be the isolated 5-shore of the third group. At any height T≥2 the fifth commutator output cannot be mixed with the other four by any automorphism, even of the whole third group. For H itself one can go further:
     
    Out(H) ≅ (Z/5^(T−1))× × PGL₄(5).

This computes an actual outer group on the 5-shore, not the entire fourth mixed rung, which still has central interactions with its other factors.

## The intrinsically marked output

Use [Hardy's switch presentation](https://github.com/eliottcassidy2000/math/blob/18bb5abf13cfe4232f80baf81cdd69a06b68f9a9/research/hardy-parallel-5-11-third-rung-characteristic-pcore-switch.md): P=O₅(H), with switch B, opposite shear C, four inputs R and four outputs L, and principal-diagonal center Z_a=C_(5^(T−1)). Brackets identify [B,R]=L and [B,C]=z, the order-five subgroup of Z_a. The former switch and the input vectors have order 5. Let D=(F₅×)² be the diagonal complement of H/P. Denote its two coordinate characters by α,β. Reading the two diagonal scalings on A=C_(5^T)×C₅ gives the D-weights

    B: α/β,   C: β/α,   R: β (multiplicity four),
    L: α (multiplicity four),    Z_a: 1.

Thus the fifth output ⟨z⟩ is exactly the fixed subspace of the derived group P′ under the third group, i.e. P′∩Z(G₃). Both constructions are characteristic. This detects the line even at T=2, where powers in P itself do not single it out. The other four outputs form [G₃,P′], also characteristic, so the distinction is an actual invariant direct decomposition of the output space.

## Exact isolated normalizer

Any automorphism of H moves its Hall 5′ complement D to a P-conjugate (Schur–Zassenhaus). Normalize it by such conjugation. On P/Z(P), the four-dimensional weight space fixes the character β under the induced automorphism of D. Among the other two weight lines, B is characterized by bracket rank five rather than one, so its character α/β also stays fixed. These two characters generate the full character group of D, hence the normalized automorphism fixes D pointwise. The rank test is needed: order data alone would permit exchanging the two one-dimensional weights.

The normalized automorphism now scales B,C by x,y∈F₅×, acts on R by M∈GL₄(5), and on Z_a by a unit u modulo 5^(T−1). No off-diagonal maps into the center are compatible with D: its weights are only 1 and α, disjoint from the B,C,R weights. More explicitly maps on the elementary-abelian eigenspaces may be represented by products within each generating block, and any two lifts of the same action differ by a central homomorphism; the latter would have to intertwine these disjoint weights and is zero. The relations then force the action on L to be xM and impose u≡xy (mod 5) via [B,C]=z. Conversely the given block assignments, fixing D and subject to that congruence, preserve every relation of Hardy's class-two presentation (including orders and the identified order-five central line), and are invertible. The group of normalized automorphisms is therefore

    S = { (x,y,u,M) : u mod 5 = xy }.

Its intersection with Inn(H) is exactly D itself: the normalizer of D in P is C_P(D)=Z_a, which acts trivially by conjugation. The injection D→S is (α,β)↦(α/β,β/α,1,βI). Quotienting S by this subgroup kills the independent reciprocal pair of scales and the scalar matrices independently. The surviving factors are u and the projective class of M. This proves the claimed Out(H). At every T the output line has independent size-one and four-dimensional blocks, not an ambient five-dimensional linear symmetry. In particular the first cross-clock shear creates a protected determinant line even though the scalar center height did not change.
