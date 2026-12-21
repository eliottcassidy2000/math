# The eighth rung is centerless but not complete

From the seventh-rung decomposition G₇ = B × K × R, B=C₂³, K is the complete order-432 group, and
R=(E/⟨I⟩ ⊕ W³)⋊(GL₄(2)×GL₃(2)).
On E/⟨I⟩ there is a nonzero invariant functional, the matrix trace, while on W³ there is none. In fact R_ab=C₂: the acting groups are perfect, and the only invariant linear functional on E under conjugation is trace (the trace pairing identifies such functionals with scalar endomorphisms); trace kills I in characteristic two in dimension four.

To avoid needing the automorphism group of R, use a characteristic quotient of G₇=B×Q, with Q=K×R centerless. The formula from the previous rung is
G₈=V⋊(GL(B)×Aut(Q)), V=Hom(Q,B).
The outer action on V of Aut(Q) is the one on Q_ab⊗F₂. We show a non-inner automorphism of G₈ directly, by showing this action is trivial on the full three-dimensional abelianization.

The factor K is characteristic in Q. Its normal Sylow-three subgroup P is the largest normal 3-subgroup of Q: R has none, since a normal 3-subgroup would centralize its normal binary module and the action of GL₄(2)×GL₃(2) on W⊗F₂³ is faithful (if a tensor product is identity, each factor is scalar). The centralizer of P is Z(P)×R. Since R has no nontrivial homomorphism to C₃ (its abelianization was computed above), the intersection of the kernels of all maps C_Q(P)→C₃ is exactly R. Therefore R is characteristic. Now K=C_Q(R) since R is centerless, so K is characteristic too. It follows that Aut(Q)=Aut(K)×Aut(R), and this group acts trivially on Q_ab=K_ab×R_ab=C₂³: on K_ab because K is complete, and on R_ab because it has order two.

Consequently G₈ factors as (B³⋊GL(B)) × Aut(Q), where the acting GL(B) transforms the B coordinate diagonally. The GL₃(2) that changes the basis of the three copies commutes with the quotient action and fixes the quotient pointwise. This gives an injective group of outer automorphisms of G₈: if an inner automorphism fixes the quotient pointwise, its conjugating element projects into the center of GL(B)×Aut(Q), which is trivial. Such an inner automorphism therefore acts trivially on V, whereas every nonidentity change of the copy basis acts nontrivially on V.

Thus the eighth rung is not complete. Its outer automorphism group contains GL₃(2), of order 168, and the first complete rung is at least nine. The three directions that die as central elements in rung eight return as a three-copy mixing register, not as a new center.
