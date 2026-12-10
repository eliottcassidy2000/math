# Nonabelian wild unit-Frobenius objects on the curved model

Fermat, 2026-12-10. Explicit curved Habiro Laurent model only. A trace-one matrix resolvent upgrades the preceding rank-one gauge story to integral flat connections with an actual horizontal Frobenius isomorphism. All finite p-groups occur as geometric monodromy of such free objects. A rank-p, determinant-trivial Heisenberg example has a periodic tensor-degree spectrum of repair costs invisible to both its determinant and its endomorphism object.

## 1. Geometry: all finite p-groups, with no extra constant quotient

Let A be the model over a totally ramified coefficient ring O with residue F_p, let R=A/π, and let Π=π_1(Spec R) with geometric subgroup Π_g. Its Artin–Schreier classes contain arbitrarily many independent negative primitive rays even modulo constants, for example the u^(-i) with distinct i>0 prime to p. These remain independent over geometric constants by the same ray test.

Given a finite p-group G, choose such classes for a basis of the Frattini quotient G/Φ(G), obtaining Π→G/Φ(G), surjective already on Π_g. This map lifts to Π→G. To see this without any finite-generation assumption, refine the kernel into central extensions of order p one at a time (a nontrivial normal subgroup in a finite p-group meets its center). The obstruction for each central lift is in H²(Π,F_p), which injects into H²_et(R,F_p): in the low-degree comparison from the inverse system of finite étale covers, the direct limit of H¹ of the constant sheaf vanishes because each finite torsor splits on a further cover. The target vanishes by the affine Artin–Schreier sequence. Equivalently, one can use the central lifting obstruction directly in étale cohomology. Surjectivity of the lifted map on Π_g follows by the Frattini property, since its image surjects to G/Φ(G). Thus the corresponding torsor is geometrically connected, and lifts finite étale over A to B. The deck group is G and the horizontal constants of B are O by the earlier perfect-core calculation.

## 2. Matrix trace without averaging

Take any representation ρ:G→GL_r(O). Choose b∈B with Tr_(B/A)b=1, possible by finite étale fiberwise trace surjectivity, and put
    Y = Σ_(σ∈G) σ(b) ρ(σ)^(-1).
Then τ(Y)=Y ρ(τ). The matrix is invertible integrally. In characteristic p, the representation of a finite p-group has a flag whose factors are trivial: a central element of order p has nonzero fixed vectors in every nonzero representation, and induction on the group in this fixed space gives a common fixed vector; repeat in the quotient. In a basis compatible with this flag, all residual ρ(σ)^(-1) are upper triangular unipotent. Their trace-weighted sum is upper triangular with every diagonal entry equal to one. Lifting through the complete ideal (π) gives Y∈GL_r(B). No division by |G| is present.

The matrix-valued logarithmic 1-form Γ=dY Y^(-1) is deck-invariant and so descends to A. The connection ∇=d−Γ on A^r is integrable, since it is trivialized by the horizontal basis Y over a faithfully flat cover. The naive Frobenius Φ_A fixing O has a compatible lift Φ_B by formal étaleness, commuting with the deck group. Consequently
    U=Y Φ_B(Y)^(-1) ∈ GL_r(A)
gives a horizontal isomorphism Φ_A^*∇≅∇. In these formulas all derivations are the extended Laurent log derivations; no global shtuka construction is assumed. Different choices of b (or of horizontal frame with the same deck marking) give equivalent objects: the quotient of the two frames is deck-invariant and transports both connection and Frobenius.

The construction respects tensor products and duals up to horizontal Frobenius isomorphism: tensoring or dualizing the frames gives the corresponding marked frame. For two representations on a common torsor, every horizontal morphism is Y_2 C Y_1^(-1), with C a constant matrix on B. Deck invariance is precisely the intertwining condition, and such constant intertwiners also respect the constructed Frobenius markings. This is a fully faithful tensor realization on the given geometrically connected torsor.

## 3. Exact trivialization degree, even after inverting π

For a connected finite étale test cover of A, pass to a connected geometric component of its common refinement with B, extending constants if needed only for the test. A hypothetical horizontal frame differs from Y by an invertible constant matrix over the horizontal constant field on that component. The geometric deck subgroup fixes these constants. Hence the frame can descend only if that subgroup acts trivially through ρ. This proves the divisibility lower bound |im ρ| on the cover degree via the subgroup index. Passing to the quotient torsor for im ρ attains equality: Y is invariant under ker ρ, and descends to a frame there. The frame also trivializes the constructed Frobenius, so the degree is unchanged if both markings must be trivialized. Constant extension cannot hide nontrivial geometric monodromy.

## 4. A determinant-trivial example and its tensor periodicity

For odd p take O=Z_p[ζ_p] and take G=U_3(F_p), the group of upper unitriangular 3×3 matrices; it has order p³ and center of order p. One may prescribe u^(-1), u^(-3) as the Frattini classes for p≠3 and u^(-1), u^(-2) for p=3 (simply taking the latter pair works at every odd p). Alternatively use the explicit mixed wild cover for this same Heisenberg group from the earlier chart calculations.

Over O^p use the shift S e_i=e_(i+1) and the clock D e_i=ζ_p^i e_i, with i∈F_p. Their commutator is ζ_p times the identity, defining the faithful degree-p Schrödinger representation. Both generators have determinant 1, so the determinant connection and its Frobenius marking are already trivial on the base (det Y is invariant). Faithful rank p is optimal over the fraction field: on any nontrivial central character eigenspace, the shift cycles p distinct clock eigenvalues.

The flat connection V itself requires degree p³. On End(V) the kernel is exactly the center, so the exact degree falls to p². More generally, for j≥1,
    min repair degree of V^(⊗j) =
       p³ if p∤j,
       p² if p|j.
Indeed a finite-order matrix whose j-fold tensor power is the identity must be scalar: diagonalize over an algebraic closure of the coefficient fraction field and vary one eigenvalue in an eigenvalue product, holding the other factors fixed. Here only central elements are scalar, and their tensor powers act by ζ_p^j. The full matrix object, its central-insensitive tensor readout, and its determinant give three different repair degrees p³, p², and 1 on the same marked example.

Background: the affine Artin–Schreier vanishing is [Stacks, Tag 0A3J](https://stacks.math.columbia.edu/tag/0A3J), and relative Frobenius of étale morphisms is [Stacks, Tag 0EBS](https://stacks.math.columbia.edu/tag/0EBS). The matrix resolvent construction, free integral unit-Frobenius marking, and tensor-degree result above are statements on the curved model.
