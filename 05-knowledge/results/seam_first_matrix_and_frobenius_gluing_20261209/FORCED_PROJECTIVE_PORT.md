# One port on each branch, two free ports globally

Let R=Z×_F5 Z, so entries are integer pairs agreeing mod 5. Prescribe the two branch outputs
\[
 C_1=\begin{pmatrix}1&1\\1&1\end{pmatrix}
   =\binom11(1,1),\qquad
 C_2=\begin{pmatrix}6&16\\21&56\end{pmatrix}
   =\binom27(3,8).
\]
They agree mod 5, defining a genuine matrix C over R. Both columns and rows in the displayed factorizations are primitive over Z. Thus any alternative integer rank-one factorization differs by a common sign only: over Q the scalar is rational; primitivity forces that scalar and its inverse to be integral. The shared transition on the reduced seam is 2 and no ±1 changes on the two branches can remove it. Hence **C has no global free width-one factorization**, even though it has width one on both branches and rank one in every fiber. Its global free width is exactly two (factor through an identity matrix of size two).

No width-two enlargement is needed if one keeps the right object:
\[
 P_2=\{(x,y)\in\mathbb Z^2:x\equiv2y\bmod5\}.
\]
The output map is given by the two original columns, and the input map by the two rows. The seam conditions are automatic: (2,7) reduces to 2(1,1), and (3,8) to 2^-1(1,1). This is a nonfree projective line, not an obstruction to descent. It is an obstruction to descent **with a free marked middle coordinate**. Its tensor square is free since the square of its transition is 4≡−1, and a sign can lift that.

## A prime-supported modification with forced length

R admits an exact all-prime Frobenius-lift system: for p≠5 take the identity (the separate F_p factors have identity Frobenius), and at 5 take Psi_5(x,y)=(x,x). Indeed R/5R is F_5[e]/e² for e=(5,0), and the latter map kills e. This base Frobenius factors through the first branch and its diagonal copy, so \(\Psi_5^*P_2\) is a free line. Thus this projective seam cannot have a strict Frobenius isomorphism globally, even though both branches trivialize.

Allow an effective modification R→P_2 that becomes an isomorphism after inverting 5. An R-linear map from R is determined by its generator (a,b). Off 5 both components must be units, so a,b are signed powers of 5; the condition a≡2b mod5 excludes both units and also excludes exactly one unit. Both must be divisible by 5. Comparing covolumes in Z² gives an index of |ab|, since R and P_2 each have covolume 5. Hence the least defect index is 25, attained by the generator (5,5). It has **length two at 5**. In fact its cokernel is cyclic Z/25: in the basis (2,1),(5,0) of P_2 the image of the basis (1,1),(5,0) of R has matrix [[5,0],[-1,5]], with Smith invariants 1,25.

This generalizes at any prime l and any transition gamma∈F_l^× not in {±1}: the smallest effective comparison supported only at l has index l² by the same argument. The two costs should not be conflated: this 5-only modification costs 25, whereas if one allows a modification at 2, the generator (2,1) has index 2. The permitted support is part of the problem, not an after-the-fact normalization.

This is a concrete finite coefficient model of the distinction between a projective seam, a strict lift on it, and a modification at a prescribed place. It is an exact common integral construction and not an absolute shtuka on the intended absolute site. In particular what is forced here is the seam module and the least support-constrained defect, not a global trace or positivity theorem.
