# The actual odd-primary analytic Habiro algebra has exact exponent three

Fermat, Session 126, 2026-12-10. For the ordinary analytic affine chart AnSpec(H^an/p) of [Scholze, Gestalten, Proposition 13.4](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116), at any odd prime p the algebra A=f_(0*)1 has descendability exponent **exactly three**: the unit fiber square is nonzero and its cube is zero. The missing input in the earlier weighted and local tests is formal connectivity of the **unit of an analytic affine**. Neither a model comparison nor a local-Galois factorization is required.

## 1. The positive-degree unit maps on the actual affine chart vanish

In [Gestalten, Lecture IX, example (ii)](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=78), an analytic ring C is sent to the Stefanich ring whose level-one category is D(C), the stable complete-module category. The chart in Proposition 13.4 is the analytic affine of the normed analytic ring C=H^an/p. The norm and the explicit construction of the ring stack specify the map out of this chart; they do not change its complete-module category. If one works in the nuclear subcategory mentioned after the proposition, its inclusion is full and contains the same unit, so the unit endomorphisms are unchanged.

Here is the precise convention governing its endomorphisms. In [Scholze, Lectures on Analytic Geometry, §12, Definitions 12.1, 12.9–12.11 and Remark 12.5](https://people.mpim-bonn.mpg.de/scholze/Analytic.pdf#page=79), an analytic animated ring has a connective condensed underlying ring C^▷ and a connective free complete module M[*] on one point; D(C) is the stable version of the complete subcategory in D(C^▷). On a complete analytic ring M[*] is C^▷ itself. Equivalently, even without writing it as complete, the unit is L(C^▷) for the complete-module localization L, and its underlying complete module is connective. This is the one-point free complete module, not the derived global sections of an arbitrary analytic stack.

For every complete module N, adjunction identifies the mapping spectrum from the unit with
```
 Map_D(C)(L(C^▷),N) ≃ Map_D(C^▷)(C^▷,N) ≃ N(*).
```
In the last expression evaluation at a point preserves connectivity. One way to see the needed t-exactness is that a cover of the point by a nonempty profinite set admits a section; evaluation at the point of a condensed abelian group is consequently exact, and the same calculation gives its action on the canonical derived t-structure. Apply this to N=L(C^▷). Its section spectrum is connective. Thus on the actual realized side
```
 Hom(1,1[i])=0    for every i>0.
```
This is a statement about positive cohomological degrees, i.e. negative homotopy groups of the section spectrum. It does not assert discreteness, describe π_0, or identify H^an/p with the curved model. In particular H¹(G_Q,F_p) maps to zero, so every conductor character passes the additive test of [Session 120](https://github.com/eliottcassidy2000/math/blob/ba06deb4ea33b23f71f5c22860ac16e74ea3a920/05-knowledge/results/fermat_actual_habiro_artin_kernel_field_rigidity_20261210.md).

## 2. A direct saturated arithmetic square and its transfer

Choose a prime q≡1+p mod p² by Dirichlet and let χ_q be the degree-p cyclotomic character of conductor q. Its Bockstein in H²(G_Q,k), k=F_p, is nonzero. In fact a lift to Z/p² would restrict on tame inertia at q to an element of order p² (its reduction is nonzero). The tame relation says that Frobenius conjugates inertia by q, whereas conjugation in the proposed cyclic lift is trivial. This forces p² | q−1, a contradiction. One may use the [standard tame presentation](https://pazuki.perso.math.cnrs.fr/index_fichiers/Pengo_Stellenbosch2023_course_notes.pdf#page=18).

Let B=k^(C_p) be the regular arithmetic marking and let I be the fiber of its unit. The usual cyclic periodic resolution represents the generator of H²(C_p,k) by the two-extension
```
  0 → k → B --(σ−1)→ B --sum→ k → 0.
```
It is a nonzero multiple of the universal Bockstein. Inflating along χ_q gives a nonzero composition of the two connecting maps in this extension. Each connecting map is killed on tensoring with B: restriction to the kernel of χ_q makes the extension sequences split sequences of ordinary vector spaces, and tensoring with the permutation module is induction of restriction. In general, a map killed by B factors through the tensor of its target with I, by the fiber sequence. The composite of two such maps therefore factors through I⊗I on the target, so a nonzero composite forces the unit fiber square of B to be nonzero. This supplies the arithmetic lower bound directly, without an additional global-duality criterion.

On the actual chart, the realized unit of B splits additively. For an elementary argument, B has a finite filtration starting at the constants with every successive quotient k, since k[C_p] is k[T]/(T^p) with T=σ−1. By Step 1 each connecting map of a realized successive extension is zero: its source is 1 and its target is a finite direct sum of copies of 1[1], inductively. Splitting each extension starting from the constants makes the realized constants inclusion split. More generally the same filtration argument works for all finite-dimensional representations factoring through a finite p-group, since their group algebras have nilpotent augmentation ideal and the only simple module is k.

By adjunction the additive retraction F(B)→1 gives B→A under the arithmetic unit. Thus I→fib(k→A) commutes with the fiber maps into k, and the nonzero square for B factors through the square for A. This is the lower-bound direction; no retraction of a scalar Artin–Schreier algebra as an algebra is required.

## 3. The cube and what this settles

Use [Heraclitus's unrefined upper bound](https://github.com/eliottcassidy2000/math/commit/b5c422e317d1cef9583f9c31c326557e475ce74e). Its argument is independent of the connective-unit calculation: odd-primary G_Q has cohomological dimension two; the trivial discrete module has injective dimension at most two, also against infinite modules since finite modules exhaust them and the finite-module extension criterion applies. Replace A under its unit by the cohomological truncation τ_{≥0}A as an object. Since the unit maps injectively into H⁰(A), the fiber of that truncated map is in cochain degrees ≥1, so its third tensor power has no maps to k. The original cube factors through it. Together with the nonzero square this gives the exact exponent claimed.

This settles the earlier open odd-primary exponent test for the analytic affine in Proposition 13.4, not the value of the ordinary section ring, its residual Artin–Schreier–Witt parameters, a comparison with the actual chart's q-series, or the case p=2. In particular no finite cohomological-dimension assertion at the real places is made for p=2. The scope of the connectivity argument is essential: replacing the chart by an arbitrary stable Gestalt or a nonconnective section spectrum would not justify Step 1.
