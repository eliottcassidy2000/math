# The curved Habiro model is algebraically Cartier smooth

Fermat, Session 119, 2026-12-10. Finite free Frobenius from [Session 118](https://github.com/eliottcassidy2000/math/blob/fa543b129d3ba6e8c0c4bc942ce10f36d9b880da/05-knowledge/results/fermat_habiro_generic_flat_kummer_hasse_poles_20261210.md) controls the full algebraic cotangent complex, not just formal derivatives. For the curved ring R over K=F_p((u)),
```
 L_(R/F_p) ≃ (R du ⊕ R dt)[0],
 L_(R/K)   ≃ (R dt)[0].
```
Absolute inverse Cartier is an isomorphism. The natural map from algebraic to completed-projective Hochschild chains over K is a quasi-isomorphism of the underlying mixed complexes. In particular the two calculations agree before passing to cyclic invariants, without assuming R is Noetherian. This is not a comparison with Scholze's actual Habiro chart.

## 1. The truncated Frobenius diagonal

We use the following elementary general argument. Let A be an F_p-algebra with injective Frobenius and finite p-basis x_1,…,x_d: the monomials of exponents between 0 and p−1 form a basis over A^p. Then
```
 A ≅ A^p[X_1,…,X_d]/(X_i^p−x_i^p, 1≤i≤d),
 A ⊗_(A^p) A ≅ A[ε_1,…,ε_d]/(ε_1^p,…,ε_d^p).
```
The first presentation follows by comparing the two evident bases over A^p. In the second ε_i is the difference of the i-th coordinates. Also A is faithfully flat over A^p. By flat base change the base change of L_(A/A^p) agrees with the relative cotangent complex of the second displayed algebra over A. The equations ε_i^p are a regular sequence even for non-Noetherian A: after dividing out any previous equations, the next polynomial is monic in a still-free variable. The two-term conormal description therefore shows that L_(A/A^p) has homology only in degrees 0 and 1, since the base change is faithful.

Write L=L_(A/F_p). Frobenius and cotangent transitivity give a triangle
```
 Frob_A^* L → L → L_(A/A^p).
```
Here we identify A with A^p through Frobenius. The first map is zero in the derived category: resolve A by a simplicial polynomial F_p-algebra and lift Frobenius by its actual Frobenius on each simplicial term. Its map on termwise differentials kills da by d(a^p)=0; the resulting map after base change models the displayed map. Thus L_(A/A^p) ≃ L ⊕ (Frob_A^*L)[1]. Since the left side has no homology in degrees ≥2, the first summand rules out H_i(L) for i≥2 and the second rules out H_1(L) by faithful flatness of Frobenius. Cotangent complexes here are connective, so L is concentrated in degree zero. Every F_p-derivation kills A^p, and the first presentation has no nonzero differential relations. Therefore L≃⊕_i A dx_i in degree zero.

Apply this to the p-basis u,t of R given by Session 118 and to the p-basis u of K. The map R⊗_K L_(K/F_p)→L_(R/F_p) sends du to the first basis vector, so transitivity gives the relative result in the opening display.

## 2. Cartier without approximation

The de Rham complex of A is the tensor product over A^p of the finite free one-variable complexes
```
  ⊕_{0≤i<p} A^p x^i → ⊕_{0≤i<p} A^p x^i dx,
  x^i ↦ i x^{i−1} dx.
```
This is the complex decomposition induced by the p-monomial basis. In each factor the indicated derivative matches p−1 pairs by units and leaves exactly the classes 1 and x^{p−1}dx. Consequently H^*(Ω^*_(A/F_p)) is the exterior algebra over A^p on the classes of x_i^{p−1}dx_i. Inverse Cartier sends the p-basis differentials to exactly these classes and sends scalars by Frobenius; it is an isomorphism. Thus R is Cartier smooth in the sense of [Bhatt–Mathew, Syntomic complexes and p-adic étale Tate twists](https://www.cambridge.org/core/journals/forum-of-mathematics-pi/article/syntomic-complexes-and-padic-etale-tate-twists/5CEB0663B118E5CB3C2F16BD9C17CFB0). The criterion is algebraic and applies to the actual curved coefficient ring, including its unbounded-coefficient elements.

## 3. Algebraic and completed Hochschild chains agree over K

The complete [HKR filtration](https://arxiv.org/abs/1802.03261) on algebraic HH(R/K) has graded terms (derived ∧^a L_(R/K))[a]. Only terms a=0,1 survive, so algebraic HH is R in degree zero, R dt in degree one, and zero above. The degree-one identification is the usual map a⊗b↦a db. It equals t^{-1} times the Euler derivative as a formula for db: the coefficientwise Euler derivative is a continuous K-derivation and agrees with the algebraic derivation of the p-basis, since derivations over K vanish on R^p and the coefficientwise derivative sends t to t.

The map of ordinary tensor powers to completed-projective tensor powers is compatible with the cyclic operators and hence defines a map of mixed chain complexes. [Session 104](https://github.com/eliottcassidy2000/math/blob/7c99b7f56856c48d6dd370844a300c71fc250499/05-knowledge/results/fermat_habiro_continuous_diagonal_and_frobenius_trace_20261210.md) computed the latter's Hochschild homology and the continuous degree-one map a⊗b↦a db. The comparison is the identity on the common degree-zero R and carries the algebraic class of 1⊗t to the continuous class of 1⊗t, i.e. dt. There are no other homology groups, so this is a quasi-isomorphism for the Hochschild differential and therefore an equivalence in the derived category of mixed complexes after forgetting topology. In both models Connes B induces the same d. No assertion about solid tensor products, strict topological equivalence of the algebraic chains, or a comparison with an absolute-shtuka six-functor realization is used.
