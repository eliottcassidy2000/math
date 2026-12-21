# The T=5 tall sixth-center tensor has at most six invariant dimensions

For the perfect-rotation tower with e=3,T=5,p≥5, [Shannon's split-center Heisenberg calculation](https://github.com/eliottcassidy2000/math/blob/b00114a93134343b87899613270f8c9ff6fc2f58/research/shannon-tall-e3-sixth-heisenberg-seam.md) writes the fifth rung as C_p×B and identifies the sixth center with Hom_(Aut B)(A,Z), where A=B_ab/pB_ab has dimension 7 and Z=Z(B) has dimension 3. There is a uniform reduction from the 21-dimensional ambient tensor to a **six-dimensional maximum**, without computing all of Aut B.

The two length-two sources in the fifth cross-Hom bank are identical H-modules: each is Hom(C_(p²),pV⊕pW) before coinvariants. Mix them by GL₂(F_p), more precisely by lifts in GL₂(Z/p²), acting H-equivariantly on M′ and by identity on L and H. These are actual automorphisms of the centerless-complement construction B=L×(M′⋊H); they do not require the named lengths to be characteristic. Reduction acts on both the top W digits in the center and the two W-coinvariant lines of A by the same natural two-dimensional representation V₀. It acts trivially on the diagonal scalar center and on the five other lines in A (three from L and two from H). The kernel of reduction acts trivially on A and Z.

Thus as modules for this subgroup of the induced action,
\[
 A\cong \mathbf F_p^5\oplus V_0,\qquad Z\cong\mathbf F_p\oplus V_0.
\]
The natural GL₂ module has no invariant vectors or covectors, and its commutant consists of scalars (commute with both elementary root subgroups). A central tensor is therefore forced to have no mixed blocks. Its only allowed entries are a row of five scalar-source coefficients taking values in the diagonal center and one common coefficient tying the two coinvariant lines to the two top digits. In particular |Z(Aut⁶ G)|≤p^6, a loss of 15 of the 21 potential dimensions. This is an invariant upper bound, not a claim these six directions all survive. Additional automorphisms must be tested on precisely those surviving blocks.

This is the named-versus-aggregate distinction from [the tournament seam archive](../05-knowledge/results/chanpak_joint_move_squares_20261201/README.md): ranks 7 and 3 reveal the space of candidates, while a real simultaneous basis change tests whether a return is intrinsic. It leaves the exact sixth center and first complete rung at T=5 open.
