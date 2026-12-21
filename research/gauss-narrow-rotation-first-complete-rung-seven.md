# The narrow perfect-rotation tower first becomes complete at rung seven

Take the rotating perfect-core family with odd p≥5, s=e−1≥2, and s<T<2s, and count the seed as rung zero. Put a=T−s and R=Z/p^a. The first complete rung is **7**, throughout this band, not just at a=1. The center disappears at 5, the second matrix leg enters at 6, and exchanging the two legs enters at 7.

## Reduction to a free matrix of three shears

By the [fourth-rung calculation](gauss-perfect-rotation-complete-complement-and-third-carry.md) and [the sharp carry boundary](euler-fourth-rotation-carry-sharp-phase-boundary.md), rung 4 is K×A, where K=J×AGL₂(Z/p^s) and A=(C_(p^a))³ is central. J is complete. The affine factor is complete by the same characteristic-translation and normalizer argument below (with its full linear group).

The p-primary abelianization of K is C_(p^s)²×C_(p^(s−1)): the first two factors are the named field and slope, and the third is the affine determinant. Because a≤s−1, Hom(K_ab,A) is M₃(R). An automorphism of K×A preserves the central A, induces an automorphism of K and has only this shear freedom. Thus rung 5 is K×(V⋊N₀), with V=M₃(R) additive and N₀=GL₃(R) acting by left multiplication.

Let N₁ act on V by X↦AXB⁻¹ for A,B∈GL₃(R), identifying (A,B) with (uA,uB) for scalar units u. Let N₂=⟨N₁, transpose⟩. Rungs 6 and 7 are K×(V⋊N₁) and K×(V⋊N₂), respectively.

## Why these are ordinary Aut steps

For each Ni its largest normal p-subgroup is the kernel of reduction mod p. In the first reduction a normal p-subgroup of GL₃(Fp) is trivial: its common fixed space is nonzero and invariant under GL₃. For the two-sided reduction, project to the two PGL₃ factors. A normal p-subgroup is trivial there because the simple normal PSL₃ has trivial centralizer and cannot meet a normal p-group nontrivially; the remaining scalar kernel is p-prime. On adjoining transpose, the same argument applies on intersecting the index-two subgroup.

Consequently in V⋊Ni the largest normal p-subgroup is V times the congruence kernel. Modulo that subgroup the center has exactly one involution, represented by the scalar −1 (for N₂, an element exchanging the projective factors cannot be central). Every involutory lift of this one is conjugate to the scalar lift, by conjugacy of complements in the preimage of its order-two subgroup. Its commutators with the normal p-subgroup generate precisely V: it inverts V and centralizes the linear congruence kernel. This defines V intrinsically, including over the nonfield rings.

An automorphism therefore gives an additive automorphism of V, automatically R-linear, normalizing Ni; any such normalizer lifts. The remaining crossed homomorphism is inner: centrality of −1 in the linear image gives 2d(g)=(1−g)d(−1). Hence Aut(V⋊Ni)=V⋊N_GL(V)(Ni).

The factors in K do not mix with this calculation. Their perfect residuals have respective nonabelian composition factors S=PSL_m(Fq), PSL₂(Fp), and PSL₃(Fp) for the matrix factor. These types are distinct. In each factor the perfect residual has trivial centralizer. For the affine and matrix factors it contains translations and the applicable special-linear factors, since elementary transvections generate the special-linear factors and their commutators with translations span the translation module. For J use its embedded I=S^m. The perfect residual of a product is the product of the residuals. An automorphism cannot send a residual into a wrong factor: a projected image would be a normal perfect group with no allowed nonabelian composition factor. It therefore preserves each residual, and each full factor is the common centralizer of the other residuals. This also proves the asserted completeness of K.

## Linear normalizers and exact first hit

* N(N₀)=N₁. Normalizing the left GL₃ preserves its R-span, the full left matrix algebra (elementary transvections and diagonal sign changes already span). Every R-algebra automorphism of M₃(R) is inner: transport the matrix units by choosing a generator of the image of the first diagonal idempotent and using the other matrix units to obtain a basis. After removing the left conjugation the map commutes with every left multiplication, so it is right multiplication by a unit matrix.
* N(N₁)=N₂. The perfect residual of N₁ is the image of the two SL₃(R) legs. They are perfect by elementary commutators. Modulo the solvable kernel they give PSL₃(Fp)². An automorphism permutes those simple factors, and preserves or exchanges the corresponding full perfect legs: an image projecting trivially to the opposite simple factor lands there only in a solvable normal kernel, so that projection of a perfect group is trivial. Thus a linear normalizer preserves or exchanges the two matrix algebras spanned by their legs. The left SL₃ also spans its algebra: transvections give off-diagonal units and (I+Eij)(I+Eji)−(I+Eij)−(I+Eji)+I gives Eii. In the preserving case use the first bullet, and in the exchanging case remove transpose first.
* N(N₂)=N₂. Within N₂ the subgroup N₁ is the kernel of the permutation action on the two nonabelian simple factors of the perfect residual modulo its solvable radical. So N₁ is characteristic and its normalizer already equals N₂.

The additions at 6 and 7 are both strict: the new right matrix action is not all scalar, and transpose exchanges the two distinct linear legs. The centers at 0 through 4 are nontrivial by the rotation and carry calculations. At 7 the group is centerless with no outer automorphisms, as claimed. This result is restricted to the narrow band; it does not move the tall boundary.

## Tournament and earlier tetrahedron dictionary

This is a matrix-specific instance of preserving both named directions before taking a symmetry quotient. The three columns of the shear board initially have fixed names; the first normalizer supplies the missing right action, and only the next permits the two whole legs to exchange. This is not the binary equal-block deposit clock from the e=2 branch. Compare the [historical two-lattice half-trace note](../05-knowledge/results/half_trace_pythagorean_petersen_gluing_20261209.md): a visible change of coordinates and a genuine exchange of legs are separate operations. Here they occur at consecutive actual rungs.
