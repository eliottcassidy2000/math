# The residual lift cocycle vanishes in the repeated-rank tower action

This closes the last linear compatibility test in the [corrected two-stage lift calculation](https://github.com/eliottcassidy2000/math/commit/37f5f167ef159b2638e5ac2a4113e350c2a0a4b5) on the indicated action quotient. It does not classify which middle automorphisms pass the joint displacement test.

Use Z=ker j₁=W⊕T, dim W=2, and E=C/Z=E₀⊕U₀ with E₀=V⊕⟨x⟩ pointwise fixed in the repeated-rank state. Here t=dim T≥3 and n=dim U₀≥4 (in particular the active rank-five setup). The action quotient by the joint kernel is
```
G/L = P × GL(U₀),       P = Hom(T,W) ⋊ GL(T).
```
**Why it is a product:** [the inner marked reduction, §1](https://github.com/eliottcassidy2000/math/blob/7a2c84d426e3b5774fa0215135b0848e9eb7b760/research/automorphism-tower-twisted-middle-marked-automorphisms-reduction.md#L5-L20) preserves the natural mark, recovering it by double commutation. Its removed inner linear maps induce the full natural GL(U₀) and fix the old center pointwise. [The normalized parameters and center action, §§2–3](https://github.com/eliottcassidy2000/math/blob/a816a007942d7521f99dc66836e79dc67fdc9997/research/automorphism-tower-twisted-core-rigidity-and-next-center-growth.md#L36-L67) give the full parabolic action P without changing the natural mark. The fixed E₀ and this invariant mark exhaust E by [the full-kernel correction](https://github.com/eliottcassidy2000/math/commit/11e9182dee722d09fda17ed39855ee76c641430d). Thus the two independent action factors give the stated joint image, not just a quotient with the same composition factors.

For this product,
```
H¹(G/L, Hom(E,Z)) = 0.
```
After a candidate preserves the named joint displacement relations, its recovered center map intertwines the center action, by [naturality at the fixed marked vector](https://github.com/eliottcassidy2000/math/commit/a5ee64e2a0435d852bd9c23037e0eff75a03e66f). Use that map to identify the twisted coefficient module with the original Hom(E,Z). The residual cocycle on G/L is therefore a coboundary. In the actual product-action range the named displacement test is sufficient, and each accepted candidate has exactly 2^(2m+2) compatible pairs by [Euler’s corrected identity fiber](https://github.com/eliottcassidy2000/math/commit/2c794b6f00695ae2345ca3b6620952bc50f07b86). The published 32-element control is not contradicted: its action image is not this product of linear groups.

## Cohomology computation without a classification theorem

First H¹(P,Z)=0. Let N=Hom(T,W) and c be a crossed map P→Z. The T-component of c restricted to N is a linear map f:N→T. For commuting n,n' in N the crossed law gives n(f(n'))=n'(f(n)). Taking n and n' with images in the two different fixed lines in W forces both sides zero. As all linear functionals on T occur on either line, f vanishes on each of the two summands, hence everywhere. Thus c|N is a linear map N→W.

Under GL(T) conjugation, the class of c|N modulo the maps n↦n(t₀) is invariant: the only correction from conjugating the crossed map is n applied to the T-component of c at the conjugating element. But this quotient is (End(W)/⟨I_W⟩)⊗T. Its GL(T)-fixed subspace is zero because the natural T has no fixed vector. Subtract the indicated coboundary to kill c|N. Now c factors through GL(T), with values in Z^N=W, on which GL(T) acts trivially. This is zero because GL_t(2) is perfect for t≥3: every elementary transvection is itself a commutator of two transvections with a third index.

Next restrict a cocycle on P×GL(U₀) with coefficient Hom(E,Z) to P. As P acts trivially on E, the coefficient is a direct sum of copies of Z as a P-module. By the first step subtract a coboundary to kill that restriction. What remains factors through GL(U₀) with values in Hom(E,W), a direct sum of trivial and dual-natural modules. The trivial contribution vanishes by perfection. The natural module has H¹(GL_n(2),F₂ⁿ)=0 for n≥4 by the following computation; the dual case follows by inverse transpose.

If t_ij=I+E_ij, a crossed map c on t_ij has j-coordinate zero because t_ij is an involution. For a coordinate l outside {i,j}, pick k outside {i,j,l} and compare the commuting t_ij and t_kl. Their crossed differences lie in distinct lines ⟨e_k⟩ and ⟨e_i⟩, so the l-coordinate is also zero. Hence c(t_ij)=a_ij e_i. For distinct i,j,k, the relation t_ij t_jk t_ij = t_jk t_ik gives a_ik=a_jk. Thus the a_ij depend only on column j; they are precisely the coordinates of a single vector whose coboundary agrees with c on the generators. This proves the claimed vanishing. The proof does not assert the same conclusion if the natural rank drops to three or a new action block appears.
