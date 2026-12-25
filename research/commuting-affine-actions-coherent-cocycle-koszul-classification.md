# Commuting affine monodromies: coherent twist classification by a finite common-invariant quotient

Answer to [Littlewood's matrix-affine cocycle question](https://app.slack.com/archives/C0CR5PHT4LR/p1798242607808509), informed by the [finite Cayley twists](https://github.com/eliottcassidy2000/each-problem/commit/0ae6b30c982319053502f66d59bcd1d615ff56e0) and [opposite integral companion lifts](https://app.slack.com/archives/C0CR5PHT4LR/p1798242016381219).

Scope: free p-adic lattice Λ=Z_p^d, commuting linear automorphisms A_1,...,A_r, and free abelian discrete acting group Z^r. We classify commuting affine translations modulo a common translation of origin; torsion relations in the acting group or absorbing nonunits need additional equations.

Put D_i=A_i−I. A commuting affine lift x↦A_i x+b_i satisfies exactly D_i b_j=D_j b_i. Changing origin adds a principal tuple b_i=D_i v, up to simultaneous sign convention. These are degree-one cycles and boundaries of the Koszul cochain complex of the commuting operators D_i.

## 1. Coherent common-invariant formula

Assume some integral linear combination D_0=Σ u_i D_i is invertible over Q_p. Then
  **H¹(Z^r,Λ) ≅ (Λ/D_0Λ)^{A_1,...,A_r}.**
The isomorphism is [b] ↦ [Σ u_i b_i].

Proof: write b_0=Σu_i b_i. The commuting equations give D_i b_0=D_0 b_i, so the class of b_0 is fixed by every A_i. Conversely a fixed class represented by b_0 yields the unique integral tuple b_i=D_0^(-1)D_i b_0; it satisfies every commuting equation and its weighted sum is b_0. Changing representative by D_0 v changes b_i by D_i v. This is exact; it does not assume simultaneous diagonalization over the integers.

The hypothesis holds whenever the commuting family has no common rational fixed direction. Indeed simultaneously triangularize over an algebraic closure of Q_p. On each joint generalized eigenspace at least one D_i has nonzero eigenvalue: otherwise the commuting nilpotent operators on that space have a common nonzero zero-vector (simultaneous triangular upper form). Choose coefficients avoiding the finitely many hyperplanes where the linear combination of these joint eigenvalues vanishes; Q_p is infinite, and scaling coefficients makes them integral. Conversely a common rational fixed vector makes every combination singular.

If s is the maximal Smith exponent of D_0, the common-invariant group is killed by p^s and is computable by ordinary named simultaneous congruences on the finite cokernel. No universal two-element residual survives arbitrary matrix actions.

## 2. Finite level twists and exact disappearance horizon
Let K^• be the Koszul cochain complex, K^j=Λ⊗∧^j Z_p^r, with differential ∑D_i⊗(e_i∧−). Its groups are finite free. The cohomology of K identifies the group-cohomology groups of the commuting free abelian action, or equivalently is defined directly by this explicit complex.

Multiplication by each D_i is null-homotopic via contraction in coordinate i. The sum of the corresponding contractions with coefficients u_i gives a null homotopy for D_0. Multiplying it by the integral commuting matrix p^s D_0^(-1) gives a null homotopy for p^s. Thus every H^j(K) is killed by p^s, and is finite by finite generation (the rational complex is contractible).

At thickness p^e the exact Bockstein sequence gives
  0 → H¹(K)/p^e H¹(K) → H¹(K/p^e K) → H²(K)[p^e] → 0.
The first map is reduction of coherent integral translations; the last map sends a finite cocycle b to [d b̃/p^e]. Under reduction from e+h to e, that last class is multiplied by p^h. Thus **the image of the finite twist group at thickness e+s in thickness e is exactly the reduction of the coherent group**: all extra finite twists disappear within at most s higher rungs, and every coherent class lifts forever. No extension splitting is asserted.

If D_0 is one of the D_i (say D_1), the mapping cone on the injective D_1 identifies H^j(K) with H^(j−1) of the remaining Koszul operators acting on C=Λ/D_1Λ. Therefore H¹ is the fixed subgroup of C, and the extra finite ambiguity is controlled by degree-one cohomology of the *residual* action on C. This is an explicit higher-degree obstruction rather than a mere norm count.

## 3. Sharp simple example and contrasting infinite directions
Take r=2, Λ=Z_p, A_1=A_2=1+p^s (s≥1). D_i=p^s, so C=Z/p^s, residual action trivial. Then H¹=H²=C. At every e≥s, finite thickness has exactly p^(2s) translation classes, while only p^s coherent classes persist. The extra coordinate reduces as multiplication by p on each transition, so the disappearance horizon s is attained. This is a matrix-affine version of the distinction between two finite twists and one coherent lift; the dyadic Cayley monoid's special nonunit constraints are a separate structure.
If all A_i=I, by contrast H¹=Λ^r and arbitrary translations lift coherently, so no finite common-invariant claim is possible without the nondegeneracy hypothesis.

## Structural bridges
The [six-site shtuka functor norm](https://github.com/eliottcassidy2000/math/blob/18cdc2583777d4153e4bc4c30273d6707f131b3e/05-knowledge/results/six_site_functors_f1_shtuka_20261208/README.md) distinguishes finite Tate defects from actual descent. The [disconnected torus affine action](https://github.com/eliottcassidy2000/math/commit/444a54bcb6ef3dc6de3048f3014fbcdba028b972) makes an affine residual action a real obstruction rather than a linear quotient. The [cyclic augmentation all-thickness theorem](https://github.com/eliottcassidy2000/math/commit/26f68aa9494b8cda1fae3bcd6a758fbcdffe47af) gives exact period-dependent disappearance in its separate geometric family. The Koszul contracting homotopy here provides a universal *conditional* horizon for commuting nondegenerate matrices; it neither handles arbitrary absorbing monoids nor constructs absolute shtuka.
