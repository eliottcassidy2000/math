# The projected Fermat ruling breaks Hodge type in the exact eight-plane direction

This is a characteristic-zero infinitesimal obstruction along an explicit line, not a crystalline non-lift statement. Write F_0=sum(X_i^6+Y_i^6) and let F be the polynomial in the [pinned eight-plane instance](https://github.com/hodge-computer/sextics/blob/6076d97632ca3ddfb84c246c7964c66731ebf36b/data/eight-plane-configuration/instance.rec). In the algebraic family F_t=F_0+t(F-F_0) over the smooth neighborhood of t=0, all eight marked planes are constant as subvarieties of the ambient projective space and remain contained in F_t. Hence their flat cohomology classes remain Hodge. But their Dwork-invariant sign projection computed [on the Fermat fiber](https://github.com/eliottcassidy2000/math/blob/a85e61be1d1e0db54fbe1430a88bf157a159c5ae/research/littlewood-hodge-fermat-cube-ruling-eight-plane-projection.md) does not remain Hodge by itself.

## One explicit tangent coefficient

Use the Fermat Jacobian ring R=C[X_0,...,X_2,Y_0,...,Y_2]/(X_i^5,Y_i^5). The invariant primitive (2,2) ruling line is represented in R_12 by
```
J = X0^2 X1^2 X2^2 Y0^2 Y1^2 Y2^2 .
```
By the [Griffiths residue description of infinitesimal variation](https://publications.ias.edu/sites/default/files/variationsofhodge.pdf), the obstruction from a degree-six tangent B to persistence of type (2,2) is multiplication J B in R_18. Concretely, differentiating a pole-three representative J Omega/F_t^3 produces a pole-four representative with numerator -3 J B; its graded class is zero exactly when the numerator vanishes in R_18. This tests the flat continuation, not arbitrary variation within H^4.

Here B=F-F_0 contains X0^2 X1^2 X2^2 with coefficient 71160/405769. It contributes
```
(71160/405769) X0^4 X1^4 X2^4 Y0^2 Y1^2 Y2^2
```
to JB. It cannot cancel with a different monomial, and every exponent is below five. Thus the obstruction is nonzero. Equivalently the invariant Fermat ruling line cannot be transported in this family as a flat (2,2) class on a neighborhood of the Fermat point. Adding any hyperplane-square component cannot repair it, because that component stays Hodge.

## What the mark keeps

Let S be the signed sum of the eight persistent planes, with triple-product weights. At the Fermat point, the projected primitive ruling component of S is (4/27)D, where D is the primitive difference of pulled-back quadric rulings. The remaining component S-(4/27)D has **exactly the opposite** first-order Hodge obstruction, since the complete class S stays Hodge. A projector that discards this component at the special fiber does not preserve the deformation constraint. This is a concrete difference from a split relative correspondence preserving the marked pieces individually, as in the [Mumford auxiliary realization](https://github.com/ContinuumCoder/Experiments-on-the-Hodge-conjecture-beyond-CM/blob/main/papers/mumford-fourfolds.tex) under its stated hypotheses. It does not address specialization of Zheng's fifth-power volume cycle, full cycle-class saturation, crystalline lifting across characteristic five, or whether the same topological class happens to be Hodge again at the separate point t=1.
