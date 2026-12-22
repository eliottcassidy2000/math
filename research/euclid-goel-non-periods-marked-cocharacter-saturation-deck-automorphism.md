# Marked cocharacter saturation, relative algebraic sheets, and automorphism towers

## Source and scope

Dave Goel's December 13, 2026 manuscript [Non-periods](https://hexagonmath.org/pdf/2612.01765v1), §§2–4 and §8, is the source of this extension. Its claimed numerical conclusions depend on the cited period-orbit results and geometric realization bridges, which the author explicitly treats as hypotheses in the partial Lean formalization. I have traced the following proof mechanism, not independently verified the preprint's transcendence or period assertions.

In §3.2–3.3 the group H has modular matrix factors with common determinant powers of a Tate coordinate s. Its derived group is a product of SL2's. The image of the Hodge–Tate cocharacter has degree one on s. The key descent passes from the joint group J to the quotient by the identity component of the projection kernel, leaving a finite central cover of H. Simple connectedness of the derived group and the degree-one torus mark kill this cover. The geometric generic fiber is consequently integral, which makes the base function field relatively algebraically closed (Lemma 3.3); pulling a regular function through a faithfully flat group projection preserves regularity. §4 then uses the extreme weights in each Peter–Weyl sector, not simply dimension, to obstruct effective realizations. Its §8 explicitly warns that omitting the primitive Tate coordinate already introduces a finite algebraic sheet.

Here is an exact root-datum/multi-mark extension of the connected-fiber step. It is a classical algebraic-group theorem with an explicit sharp numerical repair budget. It does not require any transcendence conjecture.

## 1. Root datum and sharp cover lattice

Work over an algebraically closed field k of characteristic zero. Let H be a connected reductive algebraic group, T a maximal torus, Lambda=X_*(T), and R the Z-span of the coroots inside Lambda. Given marked cocharacters mu_1,...,mu_s of H, conjugate each into T and use its vector in Lambda. The resulting classes modulo R do not depend on the Weyl choice since every simple reflection changes a cocharacter by a multiple of a coroot. Put
```
L = R + sum_i Z mu_i ⊂ Lambda.
```

Let J be any connected algebraic group mapping surjectively to H, such that all the marked cocharacters lift (up to conjugacy). Write K=ker(J→H), K° its identity component. Then:

* H'=J/K°→H is a finite central isogeny of connected reductive groups. Thus its maximal-torus cocharacter image M is a full-rank sublattice with L⊂M⊂Lambda.
* The degree and the number of geometric connected components of the generic fiber of J→H are exactly [Lambda:M].
* Every full-rank intermediate lattice L⊂M⊂Lambda actually occurs in such a central-cover example. Therefore if L has full rank the maximal possible component count is exactly [Lambda:L]; if L lacks full rank it is unbounded.
* In particular the marked data force connected fibers for every possible J iff L=Lambda.

Proof. The quotient by the connected kernel leaves a finite normal subgroup of a connected group, central in characteristic zero. The unipotent radical of H' maps trivially to reductive H, hence is trivial because the remaining kernel is finite. A central isogeny induces an injection of cocharacter lattices containing the coroots. Lifting each cocharacter is exactly membership of its vector in this image, up to Weyl conjugacy, which preserves M. Conversely, for any such M retain the coroots and roots with characters restricted to M. The reflection identities give a root datum (M viewed as cocharacter lattice and Hom(M,Z) as character lattice), and the inclusion defines a central isogeny with degree [Lambda:M], by the split reductive group isogeny theorem. See [Conrad, Reductive group schemes, root data and central isogenies](https://math.stanford.edu/~conrad/papers/luminysga3smf.pdf), and [root datum handout](https://virtualmath1.stanford.edu/~conrad/249BW16Page/handouts/rootdatum.pdf), Remark 2.12. We can realize J=H' itself. Multiplication by any integer on a missing free quotient coordinate gives unbounded index if the marks do not span rationally.

When Hder is simply connected, the quotient Lambda/R identifies with the cocharacters of H_ab. Hence all the nontrivial finite information is in the abelianization. In the paper its rank is one and a primitive degree-one mark gives L=Lambda immediately. For non-simply-connected derived groups there can also be a semisimple defect: SL2→PGL2 has degree two even though the target has trivial abelianization.

## 2. Exact Smith repair budget and field degree

Write Lambda/L ≅ Z^f ⊕ D with finite D. The minimum number of additional cocharacters whose lifts, if observed, would force all compatible projections to have connected kernel is
```
f + max_{prime p} dim_Fp(D/pD),
```
with empty maximum zero. This is the minimal generator number of the finitely generated abelian quotient: necessity follows by reduction modulo every prime and sufficiency by Smith normal form. In full rank the Smith invariants d_1 | ... | d_r of the coroot-plus-mark matrix give maximal possible sheet degree product d_i. Its finite kernel types are the quotients of Lambda/L as abstract finite abelian groups (using any algebraically closed characteristic-zero field for roots of unity). A new primitive mark in one coordinate does not necessarily repair the others.

The geometric generic fiber of J→H' is integral, being a translate of the connected group K°. Therefore the relative algebraic closure of k(H) in k(J) is **exactly k(H')**, not automatically k(H). The finite field degree is [Lambda:M], with translations by the finite central kernel as its deck group. This quantifies the step in the manuscript before using any orbit or period assertions.

## 3. Explicit two-clock obstruction and the automorphism-tower distinction

Take H=G_m² and cocharacter marks (1,1),(1,−1). Both marks are primitive and span rationally; their index is two. The maximal remaining cover is
```
H'=G_m² → H, (a,b) ↦ (s,t)=(ab,a/b).
```
Both marks lift (the two coordinate one-parameter subgroups). The hidden coordinate a has a²=st. It has integer weights (1,0) against the two lifted marks, so positivity/integrality checks on these two marks alone do not kill the extra square-root sheet. Adding the mark (1,0) rules it out by Smith index.

There is a sharp automorphism distinction: for any connected finite central cover P:H'→H, every variety automorphism A over H is translation by a constant in the finite kernel. Indeed x↦A(x)x^(−1) is a morphism into the finite kernel, hence constant on connected H'. A group automorphism over H must additionally fix the identity and is therefore itself the identity. Thus the over-base GROUP automorphism register already has no nontrivial elements when the VARIETY deck register can have arbitrarily large finite degree. Even the abstract deck group C2 in the example has trivial next ordinary Aut, while the two algebraic sheets persist. An ordinary automorphism tower is not a test of geometric connectedness or algebraic descent. The missing datum is the translation torsor, consistent with the user’s earlier marked-versus-anonymous tower distinction.

More generally a chain of compatible covers corresponds to nested intermediate lattices in Lambda/L. For full rank, its maximal number of strict prime-index steps is Omega([Lambda:L]) (counting prime factors with multiplicity), and this value is attained by a composition series of the finite abelian quotient. This is a lattice-cover filtration, not the canonical iteration G→Aut G. It explains one reason apparent tower-height and residual-field-degree calculations must remain separate.

## 4. Exact Schanuel monomial specialization (conditional)

The [prior joint logarithmic bank](https://github.com/eliottcassidy2000/math/commit/ed5ae779827a87785c3b5317b7bf6fa275898b76) derives algebraic independence of finite banks e, π, log p under complex Schanuel. For any algebraically independent t_1,...,t_r over k containing all roots of unity, a lattice M⊂Z^r yields the monomial field k(t^m:m∈M). The relative algebraic closure of this field inside k(t_1,...,t_r) is k(t^m:m∈sat(M)): choose Smith coordinates, then the omitted free coordinates are transcendental and each nontrivial Smith digit supplies a finite root extension. The algebraic degree is [sat(M):M]. This is an entirely formal field theorem, applicable unconditionally to independent indeterminates, conditionally to the numerical Schanuel bank. For the single transcendental π, the degree of k(π)/k(π^d) is d without Schanuel, agreeing with the author's warning. No new numerical period or transcendence result is claimed.

Three past mechanisms used as inputs:
* [Schanuel joint log/Pfaffian bank](https://github.com/eliottcassidy2000/math/commit/ed5ae779827a87785c3b5317b7bf6fa275898b76) keeps mixed exponent vectors before specialization.
* [Checkerboard Frobenius-preimage ordinary Aut tower](https://github.com/eliottcassidy2000/math/commit/54efb434adff81df57476ac8e37111b07f061ccd) grows a marked linear subspace by inverse images, and may stabilize in a proper field slot. Here the deck kernel can survive even when the over-base group-Aut register is trivial.
* [Minimal dyadic clock and the two anchor Smith defects](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc) exhibits same periods but distinct integral cokernels. Here rational cocharacter span/primitive individual marks similarly miss an integral finite deck.

This isolates a fully proved root-data dictionary linking the source descent, old arithmetic tensor saturation, and ordinary Aut towers. It does not prove that actual higher-rank arithmetic monodromy groups satisfy the required orbit theorem or that their Hodge–Tate marks generate the displayed lattice.
