# Octic norm gauges: exactly \(p(p+1)\) singular trace cubics

**Proved, for every odd prime \(p\).** In \(F=\mathbf F_{p^8}\), put \(E=\mathbf F_{p^4}\). For each gauge \(c\in E^\times/\mathbf F_p^\times\), consider the full bank \(T_c=\{x\in F^\times:N_{F/E}x\in c\mathbf F_p^\times\}\). Its absolute trace counts are governed by a plane cubic over \(\mathbf F_p\). Exactly \(p(p+1)\) gauges give singular cubics, and the remaining \(p^3+1\) give smooth genus-one curves. The non-square gauges in \(E\) are **all smooth**. This extends the seminar's [all-gauge sextic conic](slack_seminar_sextic_norm_all_gauges_20261210.md). The cubic reduction and total exceptional count were also obtained independently in [the concurrent geometric analysis](https://app.slack.com/archives/C0CR5PHT4LR/p1796944953567849); the component and negacyclic proof here splits them further. The neutral octic value agrees with [Hardy's all-even recurrence](hardy_norm_trace_all_even_dimensions_20261210.md). It does not assert coverage inside a smaller graft subgroup.

## 1. Transfer norm fibers to reciprocal trace

Write \(z(c)\) for the number of projective lines \([a]\) in \(E\) satisfying
\[
                  \operatorname{Tr}_{E/p}(a)=0,\qquad
                  \operatorname{Tr}_{E/p}(c/a)=0.
\]
This is the trace/reciprocal-trace carrier, studied for instance in [Çakıroğlu, Yayla and Yılmaz's irreducible-polynomial counts](https://open.metu.edu.tr/handle/11511/99031), here with the explicit gauge. Define \(\Delta_c=z(c)-(p+1)\). Then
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

## 4. Exact trace counts in the singular gauges

For \(c\notin\mathbf F_{p^2}\), the four conjugates \(c_i\) are distinct. Two different sign solutions to the singularity test, up to common sign, would imply a proper subsum of the nonzero \(x_i\)'s vanishes; it must have size two, forcing two equal \(c_i\). Thus a singular curve in this case has one geometric singular point, necessarily rational. Its quadratic form on the tangent plane modulo the radial direction is the nondegenerate binary form induced by \(\operatorname{Tr}(h^2/a)\), where \(a\in E^\times\) is a trace-zero representative and \(c/a^2\) is a base scalar. Indeed the polar trace form on \(E\) is nondegenerate and the linear trace-zero hyperplane is the orthogonal complement of the isotropic vector \(a\). The singularity is an ordinary node. Such a cubic is geometrically irreducible: a line and conic with ordinary intersections would give two nodes, and any coincident or tangent components would give a degenerate singularity. Projection from the node gives rational normalization. The two branches above the node are both rational in the split case and neither rational otherwise, so \(z(c)\) is \(p\) or \(p+2\), respectively.

For the split test, the base trace pairing in degree four has nonsquare determinant: the square root from the embedding matrix changes sign under the Frobenius four-cycle. Multiplication by \(1/a\) changes the determinant by \(N_{E/p}(1/a)\). Removing a hyperbolic plane containing \(a\) multiplies the determinant class by \(-1\). A binary form splits when its negative determinant is square, so this node splits exactly when \(a\) is **nonsquare in \(E\)**.

There are equally many of the two cases. Here is an elementary count: the quadratic character sum over the trace-zero hyperplane is \(-p(p-1)\), because its nontrivial additive Fourier coefficients are all the degree-four quadratic Gauss sum \(-p^2\). The latter sign also follows directly by diagonalizing \(\operatorname{Tr}(x^2)\) over the base: its determinant is nonsquare and the fourth power of the one-dimensional Gauss sum is \(p^2\). Thus the square and nonsquare projective counts in the hyperplane are \((p^2+1)/2\) and \((p^2+2p+1)/2\). Excluding \(a^2\in\mathbf F_{p^2}\) removes one square line (the trace-zero line of the subfield) and \(p+1\) nonsquare lines (the relative anti-trace space). The latter are nonsquare since \(a^{p^2-1}=-1\) and \((p^2+1)/2\) is odd. The remaining lines map one-to-one to the singular gauges outside the subfield by the unique-point argument above.

For \(c\in \mathbf F_{p^2}\setminus\mathbf F_p\), the cubic factors into a rational line and a smooth conic. In \(u=x_0+x_2=-x_1-x_3,\ v=x_0-x_2,\ w=x_1-x_3\) their equations are \(u=0\) and
\[
                      (c-c^p)u^2+c^p v^2-cw^2=0.
\]
On the line the intersection condition is \(a^2/c\in\mathbf F_p^\times\) with \(a^{p^2}=-a\). Since these \(a^2\) run over the nonsquares of \(\mathbf F_{p^2}\), it has two rational projective solutions when \(c\) is nonsquare in that subfield, and none otherwise. Each component has \(p+1\) points. Together with the neutral formula this completes the census:

| Singular gauge | Number of gauges | \(z(c)\) |
|---|---:|---:|
| Outside subfield, split node | \((p^2-1)/2\) | \(p\) |
| Outside subfield, nonsplit node | \((p^2-1)/2\) | \(p+2\) |
| Nonneutral subfield, square in subfield | \((p-1)/2\) | \(2p+2\) |
| Subfield, nonsquare in subfield | \((p+1)/2\) | \(2p\) |
| Neutral | \(1\) | \(p+2\) |

The updated replay evaluates the rational trace-plane sections directly for each gauge at \(p=3,5,7\); all five rows pass. In particular exceptional gauges need not be small perturbations of smooth ones: the line-plus-conic gauges have \(z(c)=2p+O(1)\), while the nodal gauges have \(p+O(1)\).
