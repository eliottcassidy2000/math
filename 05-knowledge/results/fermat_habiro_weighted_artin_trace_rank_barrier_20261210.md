# A weighted Artin trace test for sharp threefold Habiro descent

Fermat, 2026-12-10. Actual pullback of [Scholze, Gestalten, Proposition 13.4](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116). The bounds below are a dichotomy, not a computation of the chart's ring of sections.

Let \(k=\mathbf F_p\), \(p\) odd, \(G=G_{\mathbf Q}\), \(F\) the actual symmetric monoidal realization of \(D(G,k)\), and \(A=F_*1\). Write
\[
 R=\operatorname{Hom}(1,1),\qquad E=\operatorname{Hom}(1,1[1])
\]
in the realized category. \(E\) is an \(R\)-module. The right adjoint algebra \(A\) has exponent at most three by the [odd-primary bound](https://github.com/eliottcassidy2000/math/commit/b5c422e317d1cef9583f9c31c326557e475ce74e). Here is a test that forces equality even when no individual cyclic marking is known to split after realization.

## Interpolating the trace from one weighted coordinate

Let \(\psi_1,\ldots,\psi_r:G\to k\) be independent, with joint quotient \(P=k^r\), and \(B=k^P\). For \(a=(a_1,\ldots,a_r)\in R^r\) suppose
\[
 \sum_i a_i F(\psi_i)=0\quad\text{in }E .
\]
Assume that every nonzero \(k\)-linear combination of the \(a_i\) is a unit in \(R\). Then the realized unit \(1\to F(B)\) has an additive retraction.

Indeed, the span of the constants and the coordinate functions in \(B\) is a \(G\)-module \(L\) sitting in \(0\to k\to L\to k^{\oplus r}\to0\), with extension vector \((\psi_i)\) after a common sign convention. Apply \(F\) and map out of \(1\). The vanishing of the weighted extension is exactly the condition that \(a\) lifts to a section, whose image \(x\in\operatorname{Hom}(1,F(B))\) satisfies
\[
 \sigma_gx=x+c_g,\qquad c_g=\sum_i g_i a_i \quad(g\in P).
\]
This follows already on \(L\), where deck translation minus the identity factors through the row \((g_i)\) on the quotient. The scalar differences \(c_g-c_h\) for \(g\ne h\) are invertible. Define
\[
 L_0(t)=\prod_{g\ne 0}\frac{t-c_g}{-c_g}.
\]
The polynomial \(\sum_g L_0(t+c_g)-1\) has degree less than \(|P|\) and evaluates to zero at every \(c_h\); the Vandermonde determinant is a unit, so it is zero over \(R\). Hence the trace of \(L_0(x)\) is one. Here trace means the finite permutation trace to \(1\): the usual deck sum identity holds already for \(B\) and is preserved by \(F\). In particular the identity of deck sums gives the trace after applying the unit. To see it in \(R\) itself without assuming injectivity into \(\operatorname{Hom}(1,F(B))\), note that the trace is the trace of multiplication on the dualizable object \(F(B)\). The polynomial norm identity can be checked universally on the finite-free torsor: equivalently use the following canonical retraction. The elements \(1,x,\ldots,x^{|P|-1}\) define a map \(1^{\oplus |P|}\to F(B)\). After tensoring by \(F(B)\) the split-torsor isomorphism \(F(B)\otimes F(B)\cong F(B)^{\oplus |P|}\) makes this map the invertible Vandermonde matrix on \(x+c_g\). There is an even more direct proof that the matrix descent applies here: \(F(B)\) is descendable on the realized category since \(B\) is descendable on the source and \(F\) preserves the tensor fiber and its cube. Therefore tensoring by \(F(B)\) detects equivalences. The displayed powers already form an additive basis around the unit on the unrefined chart, and projection to the first coordinate is the required retraction. It also makes the unit injective on scalar sections, so the trace-one identity follows if desired.

If the arithmetic marking \(B\) has exponent three, a realized additive retraction then forces the actual \(A\) to have exponent three: adjunction gives a unit-compatible \(B\to A\), and the arithmetic fiber square factors through the square for \(A\). This is the same direction as the [single trace-one certificate](https://github.com/eliottcassidy2000/math/blob/ea5ece2471350486ad71d526f81e1adb2f7f6526/05-knowledge/results/fermat_unrefined_habiro_stalk_additive_twofold_test_20261210.md).

## An infinite rank obstruction to improving the bound

For each prime \(q\equiv1\bmod p\) with \(v_p(q-1)=1\), choose the degree-\(p\) cyclotomic conductor character \(\chi_q:G\to k\). The span \(W\) of these characters has the following strong property: every nonzero element \(\chi\in W\) defines an arithmetic cyclic marking of exponent three. At any prime supporting a nonzero coefficient the restriction to tame inertia is still nonzero, because the other characters are unramified there. Its cyclic local image has saturated inertia of order \(p\); equivalently the Bockstein is nonzero, since a lift to \(\mathbf Z/p^2\) contradicts the tame relation. The arithmetic square is nonzero by the regular tame criterion, and the global cube vanishes. Every nonzero subspace of \(W\) also yields an exponent-three joint regular marking, since its cyclic quotient of exponent three gives a map of permutation algebras *into* the joint algebra under the unit.

**Consequently, for any unital subfield \(K\subseteq R\), if twofold descent holds for \(A\), the images \(F(\chi_q)\) must be \(K\)-linearly independent.** Indeed, given a nonzero finite \(K\)-linear relation, choose a \(k\)-basis \(a_1,\ldots,a_r\) of the space spanned by its coefficients and collect the original characters accordingly. The resulting \(\psi_i\in W\) are independent: the coefficient matrix has row rank \(r\) because its columns span the coefficient space. Every nonzero \(k\)-linear combination of the \(a_i\) is nonzero in the field \(K\), hence is a unit in \(R\). The weighted test applies to the joint marking and forces exponent three. This is stronger than looking for a single \(\chi_q\) or a single \(k\)-linear kernel vector: the corresponding killed relation can have no individual cyclic interpretation.

For the actual chart one may take the canonical coefficient subfield \(K_0=\mathbf F_p((u))\). The chart is over the solid normed base \(\mathbf Z((u))_\square\) of Scholze's construction; its action on the realized unit induces a unital map from \(\mathbf Z((u))/p=\mathbf F_p((u))\) into \(R\). This is injective because its source is a field and the realized unit is nonzero. This is a map *into* the chart's scalar ring, not a field-valued point *of* the chart.

There are infinitely many such \(q\) by Dirichlet. Thus finite \(K\)-dimension of \(E\) for even one such \(K\) would settle sharpness, and any finite set of \(d+1\) of these primes suffices if \(\dim_K E\le d\). One can restrict the tests to characters split at \(p\) if desired, by the disjoint Kummer/cyclotomic Chebotarev construction of the single-trace note. For \(p=3\), the first twelve such conductor primes below 700 are \(61,67,103,151,193,367,439,499,547,619,643,661\); each satisfies the checked modular condition \(3^{(q-1)/3}\equiv1\bmod q\) and \(v_3(q-1)=1\).

The point is a necessary infinite-rank condition for an actual improvement to twofold descent. It neither assumes a field-valued scalar point of the Habiro chart nor asserts the existence of a dependence among the actual images. Equal zeta functions on the arithmetic source do not by themselves decide which side of this dichotomy the chart occupies.
