# Wild chart covers lift integrally, but not with both naive Frobenius lifts

December 10, 2026. The [finite-free cone comparison](fermat_habiro_cone_coordinate_finite_free_etale_jacobian_20261210.md) lifts to the explicit p-complete curved model with the same basis and degree. A special-fiber étale map remains étale and has a unique compatible lift of Frobenius upstairs for the chosen downstairs marking. But **two naive monomial Frobenius lifts commute with a cone-coordinate comparison only when the coordinate images themselves are Teichmüller monomials**. In particular nonlinear finite étale maps of degree divisible by p require a different upstairs Frobenius marking. We compute its first correction without invoking any comparison with Scholze's actual chart.

## 1. Mixed-characteristic finite freeness and deck action

Use the integral lift \(\widetilde R_f=\lim_m R_f(\mathbf Z/p^m)\). Its coefficients are p-torsion-free and reduction is the indicated finite-precision ring. Take mixed coordinate images of the form
\[
U=u^A t^B P,\qquad T=t^D Q,\qquad
P,Q\in\mathbf Z_p[[u t^{-L},t]]^\times
\]
for A,D>0 and comparable cutoff scales. Leading coefficients are p-adic units. At each finite precision the same normalized-tail operator \(\Psi=1+E\) applies: every E-shift is a nonzero point in one fixed cone. The inverse series converges against the curved support cuts as before, since those estimates do not use division of coefficients. The resulting basis u^i t^j, 0≤i<A, 0≤j<D, is compatible with reduction. Thus the integral comparison is finite free of rank AD and the module isomorphism is a homeomorphism also for the inverse-limit topology.

If the mod-p comparison is étale, the integral comparison is étale. It is flat and finitely presented, and its finite module of relative differentials vanishes mod p; since p is in the Jacobson radical of the complete ring, Nakayama gives vanishing integrally. The same reasoning works on all finite thickenings. By [formal étaleness and nilpotent lifting](https://stacks.math.columbia.edu/tag/0BQB), each special-fiber deck map lifts uniquely through them and hence integrally. An étale torsor on the special fiber remains a torsor: the lifted group action obeys its laws by uniqueness, and the map from the corresponding disjoint union to the fiber square is an isomorphism modulo p, hence on every finite thickening by étale lifting. This applies in particular to the [mixed polynomial Heisenberg covers](fermat_habiro_mixed_polynomial_wild_deck_groups_20261210.md), using integer representatives for their polynomial coefficients and factoring their leading units.

Choose the naive Frobenius upstairs or downstairs to mean the coefficient-fixing lift taking the two Laurent coordinates to their pth powers. Given the naive lift downstairs and the absolute Frobenius of the upstairs special fiber, formal étaleness lifts the latter uniquely as an endomorphism over the stipulated downstairs endomorphism. This gives the compatible upstairs lift Phi. It commutes with all lifted deck maps by uniqueness, since the reductions do so. These maps are continuous at every finite precision: in the finite topological basis, the lift is semilinear over the continuous downstairs map, with a finite matrix of coefficients. The inverse-limit maps are therefore continuous as well.

## 2. Elementary rigidity of the two naive lifts

A coordinate image W=u^a t^b P commutes with the naive lifts exactly if its normalized factor satisfies
\[
P(u^p,t^p)=P(u,t)^p .
\]
The constant coefficient c is a unit, and must obey c^p=c (equivalently it is a Teichmüller unit in Z_p). Divide by c, so the constant is one. If another coefficient is nonzero, choose the lex-first nonzero exponent e≠0 of the normalized cone tail. This exists since the u-exponents are nonnegative and each fixed row has t-exponents bounded below. On the left the coefficient at e is zero: if e/p is integral it is strictly smaller than e, and otherwise there is no such source term. On the right the coefficient is p times the coefficient at e. Any term involving two or more nonconstant exponents has lex degree strictly greater than e. Torsion-freeness contradicts the equation. Thus P=1 after normalization. Conversely Teichmüller monomials plainly commute.

Combining this with the special-fiber Jacobian criterion, an étale comparison commuting with *both* naive lifts has leading diagonal prime to p and is exactly a monomial comparison with Teichmüller scalars. Choosing lifts on both sides independently and then declaring compatibility would omit the nonlinear wild part.

## 3. Compute the first correction

Let Phi_0 be the naive upstairs lift and write Phi(u)=u^p+p a and Phi(t)=t^p+p b modulo p². Define
\[
e_U=(\Phi_0(U)-U^p)/p\bmod p,\qquad
e_T=(\Phi_0(T)-T^p)/p\bmod p.
\]
The difference modulo p² of two lifts of the same Frobenius, divided by p, is a Frobenius-semilinear derivation. On the mod-p algebra the p-basis u,t determines it, so the pair is the unique solution of
\[
\begin{pmatrix}
(\partial_u\bar U)^p&(\partial_t\bar U)^p\\
(\partial_u\bar T)^p&(\partial_t\bar T)^p
\end{pmatrix}\binom{a}{b}=-\binom{e_U}{e_T}.
\]
The matrix is invertible by the mod-p étale criterion. This computation does not assume that arbitrary p-adic infinite expressions can be differentiated as analytic functions; it is the algebraic p-basis derivation.

For the degree-p cyclic example y=t^{-1}, with choice of lift \(Y=y^p-y\) downstairs, the equation becomes
\[
\Phi(y)=y^p+p\left(\frac{y^{p^2}-y^p-(y^p-y)^p}{p}\right)\pmod{p^2}.
\]
Similarly the special-fiber deck translation y↦y+1 lifts to
\[
y\mapsto y+1+p\left(\frac{(y+1)^p-y^p-1}{p}\right)\pmod{p^2}.
\]
Both displayed divisions are integral polynomial operations before reduction. At p=2 the deck map is in fact \(y\mapsto1-y\) integrally, not the naive translation \(y\mapsto y+1\), and the compatible Frobenius is \(y^2+2(y^3-y^2)\) modulo four. Thus the first missing digit of the mixed-characteristic marking is completely explicit.
