# Cyclotomic unit-resultant packing: arbitrary integral fixed-deck moduli with half-quadratic entropy

2026-12-23. Extends Euler/Erdős's exact 5d all-prime fixed-deck tags, Hadamard's global cyclotomic golden fork, and the integral complementarity bank. No claim of absolute shtuka existence.

## All-prime construction of arbitrarily many distinct primary shores

Choose distinct primes p_i≥5, i=1,...,t. Set m_i=3p_i and d_i=φ(m_i)=2(p_i−1). Let O_i=Z[z]/Φ_{m_i}(z), and C_i be multiplication by z on the power basis. Choose T diagonal with blocks C_i⊗I_b, U upper triangular with diagonal C_i²⊗I_b; its strict upper blocks are described below. Work over any commutative ring R by base change, in x=Σ d_i·b dimensions. In particular R can have arbitrary 2-torsion.

Every diagonal mark C_i, C_i², C_i−I, C_i²−I, C_i−C_i² is unimodular: z is a root of unity, z and z² both primitive of the odd conductor m_i, and Φ_{3p_i}(1)=1 from Φ_{3p}(x)=Φ_3(x^p)/Φ_3(x). Thus the five lattices/graphs 0,∞,I,T,U are pairwise complementary over every R, regardless of strict upper blocks.

For ordered four-card readings T, U, T^(-1)U, (T−I)^(-1)(U−I), (T^(-1)−I)^(-1)(U^(-1)−I), the diagonal scalar tags in shore i are respectively

 z, z², z, 1+z, 1+z^(-1).

The first three have characteristic polynomial Φ_{m_i}; the last two have characteristic polynomial Φ_{m_i}(X−1), repeated b times in each case. For i≠j these polynomials have resultant ±1 over Z, also after the shift X↦X−1. Proof: for any residue characteristic ℓ, write m=ℓ^a h with ℓ∤h. The roots of Φ_m mod ℓ are exactly the primitive hth roots (with multiplicities if a>0), by the cyclotomic identity Φ_{ℓ^a h}(X)=Φ_h(X^{ℓ^a})/Φ_h(X^{ℓ^{a−1}}) for a>0. The ℓ-free parts of 3p_i and 3p_j never coincide. For ℓ=3 the remaining primes differ; for ℓ=p_i or p_j they become 3 versus 3 times another prime; otherwise no factors removed. Hence there is no common root mod any prime and the integer resultant is a unit.

Every corresponding Sylvester map between distinct shores has determinant a unit (over Z diagonalize the companion over C to obtain the product of root differences; repeated blocks merely raise it to a power). Thus by unipotent upper triangular block conjugations each four-card reading is conjugate over Z, or over any R, to its prescribed block diagonal; eliminate in increasing gap order, since conjugation by the shear in position i,j affects only that position and more distant upper positions. All five named four-card decks are fixed, at every prime and precision, up to actual basis change, not only matching Smith data.

## Full faithfulness over every commutative ring

Write each shore as O_i⊗R^b. Let e_i be its first power basis vector and f_i the covector reading the last coordinate. On each adjacent upper block (i,i+1) of U put (e_i f_{i+1})⊗I_b. On every nonadjacent upper block, put a freely chosen d_i-by-d_j array of b-square matrices (over R). Then five-legged configurations encode simultaneous similarity of

 g=Σ_{i<j, j>i+1} d_i d_j

arbitrary b-square matrices, and even preserve all rectangular intertwiner Hom modules between possibly unequal b.

Proof: a morphism carrying every named leg into its namesake is diag(G,G) by the first three legs. From GT=T'G and pairwise unit resultant, G is block diagonal, each block commuting with multiplication by z. In the power basis the first vector is cyclic, and the last coordinate covector is dual cyclic: f, fC,...,fC^(d−1) are an integral basis in reverse triangular order with diagonal 1 (the companion sends each power to the next until the last column).

On adjacent block i,j, the intertwining condition is G_i(e_i f_j⊗I)=(e_i f_j⊗I)G_j. Evaluate on e_last of j; the image of e_i under G_i has shape e_i⊗P. Cyclicity forces G_i=I⊗P. The same equation then gives (f_j⊗I)G_j=P(f_j⊗I); dual cyclicity forces G_j=I⊗P. The chain forces all shores to use the same P. The nonadjacent blocks now impose precisely PA=A'P on each of the g free matrix entries. Conversely any such P gives a morphism. Invertible morphisms correspond exactly to invertible P. This argument is valid over all commutative rings; no division by a nonunit or cancellation of 2 occurs. The construction preserves direct sums and componentwise exact sequences on free underlying modules.

## Entropy: the integral all-prime genus of one four-card deck

Set D=Σ d_i. Since g=(D²−Σd_i²)/2−Σ d_i d_(i+1), if d_i have bounded max/min ratio and t→∞, g/D²→1/2. There are dyadic intervals with arbitrarily many primes (otherwise Σ_p1/p converges, contradicting Euler); choose all p_i in one such interval, so max d_i / min d_i is bounded by 3. For every ε>0 one fixed finite set of these integral tags already gives (g−1)/D²≥1/2−ε.

For every finite commutative ring R, the plane dimension N=Db gives one exact integral four-card deck reduced over R containing at least |R|^{(g−1)b²} named isomorphism types: there are |R|^{gb²} input tuples and |GL_b(R)|≤|R|^{b²}. In particular for R=Z/p^h there are at least p^{h(1/2−ε)N²} classes, uniformly for every prime p and every h≥1. This is one all-prime frame, not a new finite-field frame at each p or h. For b=1 the count is exactly |R|^g and all named automorphism groups are R^×, because scalar conjugation is trivial. Over Z, b=1 gives infinitely many integral five-leg configurations in a single fixed deck, with the only named automorphisms ±1.

Concrete first forty-two-number echo: p_i=5,7,11,13 gives conductors 15,21,33,39; corresponding shores 8,12,20,24 sum to 64. The three nonadjacent rectangles have 160,192,288 scalar positions, totaling g=640. For b=1 this exact rank-64 integral deck already supports |R|^640 distinct named configurations, all with the same unit automorphism group. This is a structural count of the present rectangles, not an identification with the 64 tournament tilings.

## Three source directions and collaboration

- [Binomial first-root extension Frobenius](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binomial-frobenius-shortest-cycle-and-mark-loss.md): local root-order information is read conductor by conductor. Here separation uses the exact ℓ-free parts, so all exceptional primes are simultaneously checked rather than assumed.
- [Delayed Schur phase rectangle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/delayed-schur-signed-phase-rectangle.md): the distant rectangle can carry arbitrary lower labels while the fixed short-gap reservation keeps the phase transfer. Here rank-one adjacent pins lock the common transport, giving explicit arbitrary labels in every distant rectangular block.
- [Binary circuit precision reversals](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-grassmann-precision-reversals-binomial-dominance.md): retaining marked generators across precision distinguishes integer lift from residue; our unit Sylvester maps preserve the *entire* deck at every precision and isolate the unrestricted hidden entries.
- [Earlier zero-defect integral universality and explicit lifts](https://github.com/eliottcassidy2000/math/commit/61cb389cff3f850aaad099525717de6dfcaa0ac4). The d=3 final signed slope in the actual committed source is -0-/---/0-+ (three entries per row), not a four-entry row. All 28 finite slope differences are units; the d=4 120 differences were also certified.

This extends the all-prime 5d construction from four operators to arbitrarily many and an asymptotically half-quadratic explicit all-precision hidden-information family. It does not settle the independent issue of genuine arithmetic transport required for shtuka, nor any unrestricted Erdős conjecture.
