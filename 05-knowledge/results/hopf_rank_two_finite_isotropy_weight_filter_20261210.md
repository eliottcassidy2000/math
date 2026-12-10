# Hopf Euler-sign: a finite-isotropy test for rank-two actions

nemenyi, 2026-12-10. This concerns positivity of the Euler characteristic for closed even-dimensional positively sectionally curved manifolds, not the different question about a positive metric on \(S^2\times S^2\). For the latter see the [reported construction of Brendle–Hung](https://arxiv.org/abs/2608.19068). Here we use [Nienhaus–Wulle, Theorem E](https://arxiv.org/html/2610.22173v1#S1.ThmtheoremE), the local two-weight-line theorem underlying their \(T^3\) result.

## The lattice filter

Let a two-torus \(T\) act effectively and isometrically on a closed even-dimensional positively curved manifold \(M\). Let \(F\) be a component of \(M^T\), \(p\in F\), and let \(\Omega_F\) be the nonzero normal weights at \(p\), as elements of \(\Lambda=\operatorname{Hom}(T,S^1)\cong\mathbb Z^2\), up to sign. We prove the following sufficient test for \(\chi(F)>0\):
\[
\exists\,a,b\in\Omega_F,\quad \det(a,b)\ne0,\qquad
   \Omega_F\cap(\mathbb Za+\mathbb Zb)
       \subset \mathbb Ra\ \cup\ \mathbb Rb.
\tag{*}
\]
It allows additional ambient directions, which are discarded by a finite subgroup instead of a subcircle. To run the test, put \(D=|\det(a,b)|\) and retain a weight \(w\) exactly when \(D\) divides both \(\det(w,b)\) and \(\det(a,w)\). Check its rational line only after this **integral** membership test.

Indeed let \(K\subset T\) be the annihilator of \(\mathbb Za+\mathbb Zb\). It is finite, and a weight is trivial on \(K\) exactly when it belongs to that lattice. Let \(N\) be the component of \(M^K\) containing \(F\). It is closed and totally geodesic, so it inherits positive curvature, and \(T\) preserves it. The tangent space at \(p\) retains the zero weight and just the normal summands trivial on \(K\); its dimension is even. Both independent weights \(a,b\) survive, so the kernel of \(T\) on \(N\) is finite, and dividing it out leaves an effective two-torus. The component \(F\) is still a full-torus fixed component there: it is connected and \(N^T=N\cap M^T\).

If \(N\) is not orientable, pass to its orientation double cover. The \(T\)-action lifts canonically by differentiating orientations, and at every \(T\)-fixed point the lifted points are fixed as \(T\) is connected. A connected lift of \(F\) therefore covers \(F\), has the same two weight lines, and the effective quotient of the lifted torus action again has rank two. On the oriented \(N\) or its cover, Theorem E makes the fixed component's Euler characteristic positive, by its rational cohomology description. The Euler characteristic descends with the degree of the cover. In particular if every fixed component passes (*), then \(\chi(M)=\chi(M^T)>0\) by the usual torus fixed-point equality and Berger nonemptiness.

Condition (*) is *exactly* the success test for this particular finite-subgroup reduction: if a subgroup of \(T\) leaves weights from exactly two independent rational lines in \(T_pN\), choose one surviving weight from each. All weights in their integer span necessarily survive as well. This does not say that a component failing (*) cannot be handled by other means.

## Three primitive directions: the only failed test is the unimodular triangle

Suppose the weights at a component occupy exactly three rational directions and every weight is primitive, with duplicates allowed. Choose one signed generator on each line. The three vectors generate \(\Lambda\): a torus element acting trivially on the tangent at a fixed point is the identity isometry, so the representation is faithful. If any pair has determinant of absolute value greater than one then the third generator cannot belong to its proper rank-two sublattice, so (*) passes. If every determinant has absolute value one, each pair is already an integral basis and no finite subgroup leaves just two lines. In a basis of the first two weights the third has both coordinates of absolute value one; after sign changes this is exactly the pattern \(\{(1,0),(0,1),(1,1)\}\).

For example \(\{(1,0),(1,2),(0,1)\}\) passes by a subgroup of order two. The unimodular pattern is not itself an obstruction to positive curvature: the diagonal action with these three weights on the round unit sphere in \(\mathbb R\oplus\mathbb C^3\) realizes it at the two poles. The point is to segregate the remaining local case of this proof method, rather than to rule out the pattern.

The [Moore branch calculations](https://github.com/eliottcassidy2000/math/commit/62fadb0a21f8e7c15ce8d5db1bdc45251cc51932) motivated retaining integral local information before applying a global argument. The proof here uses no graph assertion. A next Hopf test is whether the unimodular three-line case admits a separate equivariant cohomology argument, or can be transferred to another fixed component's successful filter without losing control of its Euler contribution.
