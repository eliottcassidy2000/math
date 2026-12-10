# Global torsion and characteristic localization for Habiro component nerves

For the curved-model additive cover t↦t^(p^e)+ut, put W=(F_(p^e),+) and H=F_(p^e)^×⋊C_e. Let Q=BW/H, the strict component nerve identified in [the arithmetic Čech computation](https://github.com/eliottcassidy2000/math/commit/98181f2aac07f040e7834acd1722066900ecc6bc). Two complementary statements hold in all cohomological degrees:
1. Positive integral homology and cohomology of Q are finite p-primary groups killed by p^min(e,1+v_p(e)). In particular all non-p torsion is excluded, without averaging over wild Frobenius.
2. For wild Frobenius p|e, invert the top characteristic class z supplied by [the nonfree-locus construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796925517535829). The result is exactly the corresponding localization of the **full affine semilinear Borel ring**. Before localization Q already contains a polynomial subalgebra on e algebraically independent classes.

These are component-nerve statements, not ring étale or solid descent cohomology.

## Torsion: two different integral norm operations

Use homogeneous bar chains for BW: each generator is the simultaneous left W-orbit of a tuple (w_0,…,w_n); the boundary drops coordinates with alternating signs. The insertion operator
```
S[(w_0,…,w_n)] = Σ_(w∈W) [(w,w_0,…,w_n)]
```
is well-defined modulo left W and commutes with **every automorphism of W**, since each such automorphism permutes the terms of the sum. On augmented chains ∂S+S∂=|W| times the identity, including degree zero with S(1)=|W| times the vertex. The contraction therefore descends integrally to H-coinvariants, which are the unnormalized chains of the strict quotient. All reduced homology is killed by |W|=p^e; there is already no rational or non-p part.

There is a second norm in the opposite direction. For the quotient map π:BW→BW/H, the map T:C_*(BW/H)→C_*(BW) defined by T([σ])=Σ_(h∈H)hσ is well-defined and commutes with faces. Stabilizers are counted with multiplicity, so no freeness hypothesis is needed. The composition πT is |H|. Positive integral homology of an elementary abelian p-group is killed by p: the cyclic factors have Z/p homology in odd positive degrees, and the split integral Künneth sequence iterates, with only tensor and Tor terms of exponent p. Consequently p|H| kills positive homology of Q. Combining the two annihilators leaves p^min(e,1+v_p(e)). Every degree has finitely many simplices, so these homology groups are finite; the universal coefficient sequence gives the same bound in positive integral cohomology. The same prime-exclusion argument applies to BW/H for **any** finite automorphism group of a finite p-group W, not just this Čech nerve.

## Localization: retain the whole Borel readout off the corner

Write e=p^a b with p∤b, let Y be the scalar quotient followed by the tame C_b quotient, and take the remaining wild C_(p^a) action. Put A=Y^(C_p), with C_p its unique order-p subgroup, so A is the nonfree subcomplex. It consists of normalized tuples in the subfield F_(p^(e/p)), modulo the tame action. To check passage past that tame action, note that if an order-p action agrees on a tuple with a commuting tame action τ, iterating p times fixes the tuple by τ^p, hence also by τ. Thus there are no added fixed orbits. The wild action on the cells of Y outside A is free. The strict quotient is the homotopy pushout
```
B=Y_hC_(p^a)  ←  D=A_hC_(p^a)  →  A/C_(p^a).
```
The Borel ring of B agrees over F_p with the cohomology of B(W⋊H): the earlier tame quotient identifies with the corresponding homotopy quotient in mod-p cohomology by averaging. On D the affine action is through subfield translations, subfield scalars and Frobenius. The subfield and its complement are both invariant under that action. The reduced permutation representation on F_(p^e) thus has a trivial summand on this corner. Its top Stiefel–Whitney (p=2) or Chern class (p odd) ζ∈H*(B,F_p) restricts to zero there. The pair (ζ,0) lifts to z∈H*(Q,F_p) by Mayer–Vietoris; in particular z restricts to zero on A/C_(p^a).

The exact restriction and connecting sequence is a sequence of modules over F_p[z], with the action on each corner given by restriction (the connecting map obeys the cup-product projection formula). Localizing throws away both H*(D) and H*(A/C_(p^a)), so restriction induces an isomorphism of graded rings
```
H*(Q,F_p)[1/z] ≅ H*(B(W⋊H),F_p)[1/ζ].
```
This is stronger than the existence of nonvanishing powers: every Borel class times ζ is in the restriction image before localizing, and every class in the restriction kernel is killed by z.

For the algebraic-independence statement, restrict the characteristic classes of the permutation representation to W. The resulting total class records all linear characters; its Dickson coefficients d_i are the e coefficients of the linearized polynomial ∏_{ℓ∈W^*}(T+ℓ), with ℓ represented in degree one for p=2 and by its degree-two Chern/Bockstein class for odd p. These coefficients are algebraically independent: each of the e coordinate linear forms is an integral root of this monic polynomial over the coefficient ring, so that ring has transcendence degree e. The top coefficient is the restriction of ζ. Lift ζ and the e−1 products of ζ with the other corresponding characteristic classes, by the restriction-image statement above. Their restrictions to BW are the functions d_0,d_0 d_1,…,d_0 d_(e−1), which remain algebraically independent (invert d_0). Thus the e lifts are algebraically independent in H*(Q,F_p) itself. This does not claim a finite presentation for the unlocalized strict quotient ring.
