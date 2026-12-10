# Artin–Schreier classes of the curved Habiro model

December 10, 2026. The [compact curved model](fermat_habiro_curved_model_compact_banach_tower_20261210.md) has zero degree-one endomorphisms of its static analytic unit. This does **not** mean its underlying ordinary affine scheme has zero étale degree-one cohomology. The latter admits an explicit coefficient model of dimension continuum. This uses the same Frobenius that appears in the [finite-free and de Rham calculation](https://github.com/eliottcassidy2000/math/commit/9f73038b878054bf89725aa225952658b8401615), but a different operator, \(F-1\).

Let \(R_f\) be the curved support ring over \(k=\mathbb F_p\), and let \(F(x)=x^p\), acting on exponent pairs by \(e\mapsto pe\). Order pairs \(e=(a,b)\) lexicographically with \(a\) first. Call a pair primitive if it is not in \(p\mathbb Z^2\). Let \(V_-\subset R_f\) be the closed coefficient subspace supported on primitive lexicographically negative pairs. Then
\[
 R_f/(F-1)R_f \ \cong\ k\oplus V_-.
\]
The isomorphism is topological as an isomorphism of additive \(k\)-spaces with the quotient topology. For each primitive negative pair \(e\), the coordinate of the class is the finite sum of the coefficients on \(e,pe,p^2e,\ldots\); the constant coefficient is also retained. In particular \(F-1\) has closed image.

## The contracting half

Use the neighborhood condition \(a+w(b)\ge M\), where \(w(b)=c f(b)\) for \(b\ge0\), and \(w(b)=-C f(-b)\) otherwise. The support of an element has at most finitely many violations of each fixed condition. If \(a,b\ge0\) are not both zero, \(p^ja+c f(p^jb)\) goes to \(+\infty\) uniformly over such integral pairs. If \(a>0,\ b<0\), the support has only finitely many exceptions to \(a-C f(-b)\ge1\). For all other pairs, \(f(p^j(-b))\le p^j f(-b)\) gives curved weight at least \(p^j\). The finite exceptional exponents also contract individually since \(f(s)=o(s)\).

Thus for every positively supported \(z\), \(F^jz\to0\), and \(-\sum_{j\ge0}F^jz\) solves \((F-1)x=z\) there. Completeness and the additive subgroup neighborhoods ensure convergence of this series. Its inverse operator is continuous: the Frobenius iterates preserve every fixed cut with \(M>0\) on the positive half, by the same inequalities.

## The expanding half and the primitive record

Every negative orbit has only finitely many occupied terms, since its curved weight goes to \(-\infty\) at every fixed cut. Let \(z_j\) denote the coefficient on \(p^je\) and \(\sigma_e=\sum_j z_j\). Collapse those sums to the primitive exponents, yielding \(\Pi(z)\). To see that \(\Pi(z)\) has admissible support, use the following stronger observation.

Fix an output cut \(M,c,C\), with \(M>0\). If a negative exponent \((a,b)\) violates it, all its forward dilates violate a single stronger input cut. For \(b<0\) or \(b=0\) this follows from \(a\le0\) and the negative weight. For \(b>0\) one has \(a\le-1\). Take \(c'=c/(2(M+1))\). Then
\[
 a+c'f(b)< a(1-c'/c)+(c'/c)M\le-1/2,\qquad
 p^j a+c'f(p^jb)\le p^j(a+c'f(b)).
\]
Hence all offending output exponents are produced from the finitely many input support exceptions under this stronger cut, each input contributing to only finitely many earlier exponents. The same argument proves continuity and applies to any of the partial orbit sums.

For \(z-\Pi(z)\), set \(x_j=\sum_{\ell>j}z_\ell\) on each negative orbit. The recurrences \(-x_0=z_0-\sigma_e\) and \(x_{j-1}-x_j=z_j\) for \(j>0\) give \((F-1)x=z-\Pi(z)\), and the preceding cut argument proves \(x\in R_f\). Conversely, the orbit sums of \((F-1)x\) vanish by telescoping, and its constant coefficient is zero. This proves the claim, including the topology, since the constant and primitive-coordinate inclusion is a continuous section of the quotient map.

## Static unit versus a nonsplit étale cover

The standard [Artin–Schreier sequence for affine schemes](https://stacks.math.columbia.edu/tag/0A3J) now identifies \(H^1_{\acute et}(\operatorname{Spec}R_f,\mathbb F_p)\) with \(k\oplus V_-\). Every arbitrary coefficient sequence on \((-1,b)\) with \(b=1,2,\ldots\) is admissible since \(-1+c f(b)\to+\infty\), and all these pairs are primitive. Thus the quotient contains a full countable product of copies of \(k\), of dimension continuum over the finite field; the countable total exponent lattice gives the matching upper cardinal bound.

For example \(Z^p-Z=u^{-1}\) defines a degree-\(p\) étale torsor with no \(R_f\)-section. Yet it splits **additively** as a module: its finite trace on \(-Z^{p-1}\) is 1, by summing \((Z+i)^{p-1}\) over \(i\in\mathbb F_p\). This is a concrete reason not to identify the static unit's module endomorphism cohomology with the affine scheme's constant-sheaf cohomology. Neither observable computes Scholze's actual analytic realization without the missing comparison.
