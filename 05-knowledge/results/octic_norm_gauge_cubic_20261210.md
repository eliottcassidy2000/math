# Octic norm gauges: exactly \(p(p+1)\) singular trace cubics

**Proved, for every odd prime \(p\).** In \(F=\mathbf F_{p^8}\), put \(E=\mathbf F_{p^4}\). For each gauge \(c\in E^\times/\mathbf F_p^\times\), consider the full bank \(T_c=\{x\in F^\times:N_{F/E}x\in c\mathbf F_p^\times\}\). Its absolute trace counts are governed by a plane cubic over \(\mathbf F_p\). Exactly \(p(p+1)\) gauges give singular cubics, and the remaining \(p^3+1\) give smooth genus-one curves. The non-square gauges in \(E\) are **all smooth**. This extends the seminar's [all-gauge sextic conic](slack_seminar_sextic_norm_all_gauges_20261210.md); the neutral octic value agrees with [Hardy's all-even recurrence](hardy_norm_trace_all_even_dimensions_20261210.md). It does not assert coverage inside a smaller graft subgroup.

## 1. Transfer norm fibers to reciprocal trace

Write \(z(c)\) for the number of projective lines \([a]\) in \(E\) satisfying
\[
                  \operatorname{Tr}_{E/p}(a)=0,\qquad
                  \operatorname{Tr}_{E/p}(c/a)=0.
\]
This is the trace/reciprocal-trace carrier, studied for instance in [Özbudak and Çakıroğlu's irreducible-polynomial counts](https://open.metu.edu.tr/handle/11511/99031), here with the explicit gauge. Define \(\Delta_c=z(c)-(p+1)\). Then
\[
 \#(T_c\cap\{\operatorname{Tr}=0\})=(p-1)(p^3+1-p\Delta_c),\qquad
 \#(T_c\cap\{\operatorname{Tr}=t\})=p^4-p^3+p\Delta_c\quad(t\ne0).
\]

Indeed, for relative trace \(s\in E\) and norm \(v\in E^\times\), the number of elements in \(F\) with those relative coordinates is \(1-\chi_E(s^2-4v)\). The number of ordered pairs in \(E\) with sum \(s\) and product \(v\) is \(1+\chi_E(s^2-4v)\). For a nontrivial additive character \(\psi\) of the base, the two sums against \(\psi(\operatorname{Tr}_{E/p}s)\) are therefore negatives. Summing the ordered pairs with \(v\in c\mathbf F_p^\times\) gives \(pZ+1\), with \(Z=\sum_{a\ne0,\ \operatorname{Tr}(c/a)=0}\psi(\operatorname{Tr}a)\). Scaling each projective line yields \(Z=pz(c)-(p^2+p+1)\), since inversion and multiplication by \(c\) count \((p^3-1)/(p-1)\) eligible projective lines. Absolute trace orthogonality, \(|T_c|=(p-1)(p^4+1)\), and base-scalar symmetry give the two formulas.

## 2. Singular criterion in the split coordinate plane

Over an algebraic closure write the four Frobenius coordinates as \(x_i\) and the four conjugates of \(c\) as \(c_i\), \(0\le i\le3\). The trace plane is \(\sum x_i=0\); in it the cubic is
\[
                       \sum_i c_i\prod_{j\ne i}x_j=0.
\]
These equations descend to the base field. No rational projective point from \(E\) lies on a split coordinate hyperplane. The six geometric boundary points have exactly two zero coordinates; if there is one zero only, the nonzero remaining product contradicts the cubic, and three zeros contradict the plane. At any of these six points, the partial derivatives at the two zero coordinates are nonzero and the other two are zero, so the point is nonsingular on the plane.

On the split torus the cubic is equivalent to \(\sum c_i/x_i=0\). Its restricted gradient vanishes precisely when the four \(c_i/x_i^2\) are all equal, so up to scale \(x_i=\epsilon_i\sqrt{c_i}\), with \(\epsilon_i=\pm1\). Such a point lies on the trace plane exactly when the signed sum vanishes, and then the reciprocal equation holds automatically. Writing \(b^2=c\), the exact singularity test is therefore
\[
                    \sum_{i=0}^3\epsilon_i b^{p^i}=0
          \quad\text{for some choice of signs.}
\]
A smooth plane cubic has genus one; hence \(|\Delta_c|\le2\sqrt p\) by Hasse for all smooth gauges. Substitution into the trace formulas gives a uniform estimate for the full trace distribution.

## 3. Exactly which gauges can fail smoothness

For \(c\) a square, take \(b\in E^\times\). With \(\sigma\) the \(p\)-Frobenius, split \(E\) into its \(+1\) line, its \(-1\) line, and its dimension-two kernel of \(\sigma^2+1\). A signed polynomial in \(\sigma\) has the following kernels. All-plus omits the \(+1\) component and admits the other two. Alternating signs similarly omit the \(-1\) component. The remaining two-plus/two-minus patterns have kernel \(\mathbf F_{p^2}\), the first two lines together. Three signs against one are invertible, since at the four roots of \(X^4-1\) their difference from the all-plus polynomial is a nonzero monomial of coefficient \(\pm2\) except at 1, where the value is \(\pm2\) as well. Thus a square root avoids all exceptional kernels exactly when **each of its three components is nonzero**. There are \((p-1)^2(p^2-1)\) such roots.

For \(c\) nonsquare, \(b^{p^4}=-b\). On that dimension-four minus space, Frobenius has minimal polynomial \(X^4+1\): it is annihilated by that polynomial, and no nonzero linearized polynomial of smaller degree can vanish on \(p^4\) elements. For all eight sign patterns with leading sign fixed to \(+1\), multiplication by \(\sum\epsilon_i X^i\) in \(\mathbf Z[X]/(X^4+1)\) has determinant 8 (the four columns are successive negacyclic shifts). The replay checks the eight integer \(4\times4\) determinants directly. Thus each is invertible at odd \(p\), proving that nonsquares are always smooth.

All base scalars are squares in \(E\). A square gauge has \(2(p-1)\) nonzero square roots when counted across its \(p-1\) values of \(c\). Hence the number of singular gauges is
\[
       \frac{p^4-1-(p-1)^2(p^2-1)}{2(p-1)}=p(p+1),
\]
leaving \(p^3+1\) smooth gauges.

At the neutral gauge \(c=1\), zero trace and reciprocal trace mean that both odd elementary coefficients of the degree-four Frobenius characteristic polynomial vanish. Thus for degree-four \(a\), its negative is a conjugate, necessarily \(a^{p^2}=-a\). Inside \(\mathbf F_{p^2}\) the solutions are instead the anti-trace line \(a^p=-a\). These disjoint nonzero subspaces give \(z(1)=(p+1)+1=p+2\), hence the neutral census. The [finite replay](../../04-computation/experiments/octic_norm_gauge_cubic_20261210.js) checks signed kernels and neutral trace counts for \(p=3,5,7,11,13\), and directly checks the Hasse bound on each smooth gauge for \(p\le7\).
