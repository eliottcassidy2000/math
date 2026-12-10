# Arithmetic Galois closures of additive curved Habiro covers

December 10, 2026. The [exact substitution rank theorem](https://github.com/eliottcassidy2000/math/commit/6b8cb9e6b69d8ee30e6e1002144ebdfb0088a402) gives étale covers whose reduction is purely inseparable. Their arithmetic deck group can nevertheless be trivial. For additive polynomials the minimal Galois closure and the missing deck transformations are determined exactly by a constant field.

Let \(K=\mathbf F_p((u))\), let \(R\) be the induced curved Laurent algebra, and take
$$
B(T)=T^{p^e}+\sum_{i=0}^{e-1}a_i T^{p^i},\qquad
v(a_i)>0\text{ for }a_i\ne0,\qquad a_0\ne0.
$$
Write \(A=\phi_B(R)\subset R\) for the image of \(t\mapsto s=B(t)\). Let \(W=\ker B\) in a separable closure of \(K\), and write \(K'=K(W)\) and \(H=\operatorname{Gal}(K'/K)\). Then the Galois closure over the generic point of \(A\) is the fraction field of the connected finite étale cover
$$
A\ \longrightarrow\ R'=R\otimes_K K',
\qquad
\operatorname{Gal}(R'/A)=W\rtimes H.
$$
The original cover has deck group \(W^H=W\cap K\). Here \(W\) is a vector space of dimension \(e\) over \(\mathbf F_p\), with the natural action on its roots.

## Constant extension does not split the curved ring

The field \(K'\) is a finite complete discretely valued equal-characteristic extension; extend \(v\) using \(v(u)=1\). A fixed finite \(K\)-basis of \(K'\) identifies a coefficient valuation with the minimum of the coordinate valuations up to a bounded additive error, by equivalence of norms on finite-dimensional spaces over a local field. Therefore the original weighted Laurent coefficient cuts give
\(R\otimes_K K'\cong R_{K'}\), the curved series over \(K'\), as topological algebras. The multiplication is the same coefficientwise convolution on the dense Laurent polynomials and extends continuously. The [moving Gauss-window domain proof](https://github.com/eliottcassidy2000/math/commit/34cc692a0f012aca81d3024e8c95982b4ccdc4b9) uses only the valuation and the support bounds, and works over \(K'\) unchanged. Thus \(R'\) is a domain. This supplies the constant-field disjointness needed for the generic degree, rather than assuming it for an arbitrary completion.

## Translation and descent

All roots of \(B\) have positive valuation apart from zero: if a nonzero root had \(v(z)\le0\), the leading term would have strictly smaller valuation than every other term. The derivative is \(a_0\), so there are exactly \(p^e\) distinct roots, forming \(W\). The substitution theorem gives \(R=A[t]\) with basis \(1,t,\dots,t^{p^e-1}\). Consequently
$$
 R\cong A[T]/(B(T)-s).
$$
The displayed quotient is finite étale because its derivative is the unit \(a_0\). Over \(R'\) any two roots of \(B(T)-s\) differ by a distinct element of \(W\), and every nonzero such difference is an invertible constant. Each \(w\in W\) gives the deck translation \(t\mapsto t+w\) after constant extension. These are continuous because the coordinate has residual order one (or by the finite free presentation); the constants act by \(H\) fixing \(t\). Together they give the stated semidirect product.

More explicitly, over \(A'=A\otimes_K K'\), the torsor identity
\(R'\otimes_{A'}R'\cong\prod_{w\in W}R'\) is the Chinese remainder decomposition at these roots. The constant Galois decomposition \(K'\otimes_K K'\cong\prod_{\sigma\in H}K'\) gives the analogous product over \(W\rtimes H\) for \(R'\otimes_A R'\). Thus this is a connected Galois cover in the ordinary algebraic sense; see [Stacks, Galois covers of connected schemes](https://stacks.math.columbia.edu/tag/03SF).

Write \(F=\operatorname{Frac}(A)\). Since \(R'\) is finite free of rank \(p^e[K':K]\) over \(A\) and is a domain, its generic degree is that rank. It is generated over \(F\) by the roots of \(B(T)-s\): they include \(t\), and their differences include every element of \(W\), which generates \(K'\). Hence it is exactly the splitting field, with no extraneous constant extension. To descend a deck transformation of \(R/A\), its image of \(t\) must be \(t+w\) in \(R'\), and it belongs to \(R\) exactly when \(w\in W^H\). The fixed-element claim follows either from coefficientwise descent or by expanding in a constant-field basis.

## The explicit rank-\(Q\) example

For \(Q=p^e\) and \(B(T)=T^Q+uT\), let \(\lambda^{Q-1}=-u\). Then
$$
 W=\lambda\mathbf F_Q,\qquad K'=\mathbf F_Q((\lambda)),\qquad
 H=\mathbf F_Q^\times\rtimes\operatorname{Gal}(\mathbf F_Q/\mathbf F_p).
$$
Indeed the nonzero kernel elements are precisely the nonzero multiples of \(\lambda\) by \(\mathbf F_Q\); their ratios recover \(\mathbf F_Q\). The constant extension consists of the unramified degree \(e\) extension followed by the Eisenstein degree \(Q-1\) extension. Frobenius on \(\mathbf F_Q\) lifts fixing \(\lambda\) and acts by the \(p\)-power on the tame multiplication group. On the \(Q\) geometric sheets the Galois closure therefore acts as the full affine semilinear group \(x\mapsto a x^{p^j}+b\) of \(\mathbf F_Q\). For \(Q>2\) the original cover has **trivial** deck group: a nonzero kernel constant has valuation \(1/(Q-1)\), not an integer. For \(Q=2\) it already is the nontrivial translation torsor over \(K\). This is a classification of the curved model's additive covers, not an identification with Scholze's normed chart or a result on the planar Jacobian conjecture.
