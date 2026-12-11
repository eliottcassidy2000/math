# The divided-Frobenius fibres split into opposite primitive rays

The [untwisted curved-model fibre](./fermat_curved_habiro_untwisted_frobenius_fiber_20261211.md) leaves the quotient by exponent dilation. This quotient and its higher divided-Frobenius counterparts can be evaluated exactly. In the rank-two curved model, one primitive ray contributes either an allowed constant tail or a summed boundary obstruction, depending on its direction. As a consequence the positive-weight fibres have only two adjacent cohomological degrees. The calculation is for the explicit integral coefficient model, not the analytic Habiro Tate object and not an identification with prismatic cohomology.

Use \(D\) for the coefficientwise integral log complex with exponents \(a=(a_1,a_2)\in\mathbf Z^2\), and \(\Phi=p^jT\) in cochain degree \(j\), where \(T\) pushes families along exponent multiplication by \(p\). On constants \(T=1\). For \(m\ge0\) put
\[
 N_mD^j=p^{\max(m-j,0)}D^j,\qquad
 F_m=\operatorname{fib}\bigl(\mathrm{incl}-\Phi/p^m:N_mD\longrightarrow D\bigr).
\]
This is a literal subcomplex and integral divided map; it is a toy filtration inspired by [Bhatt–Scholze's Nygaard filtration](https://people.mpim-bonn.mpg.de/scholze/prisms.pdf#page=102), not an imposed comparison with it.

Let \(P_+\) and \(P_-\) be the allowed primitive coefficient families (exponents not both divisible by \(p\)) supported on the positive and negative lexicographic cones, respectively. So positive means \(a_1>0\) or \(a_1=0,a_2>0\). Then the complete additive answer is
\[
\begin{array}{c|c|l}
m&i&H^i(F_m)\\ \hline
0&0&\mathbf Z_p\\
0&1&\mathbf Z_p\oplus P_-\\
1&1&\mathbf Z_p^2\oplus P_+\\
1&2&\mathbf Z_p^2\oplus P_-\\
2&2&\mathbf Z_p\oplus P_+\\
2&3&\mathbf Z_p
\end{array}
\]
All unlisted entries vanish, including all groups for \(m>2\). These are cohomological, not homotopy, indices.

## Exact orbit sums and their support

Write the first exponent coordinate as \(a\), the second as \(b\), and let \(f\) be the increasing concave cutoff with \(f(n)=o(n)\). An allowed family has only finitely many coefficients nonzero mod \(p^N\) outside each cut \(a+cf(b)\ge M\) for \(b\ge0\), \(a-Cf(-b)\ge M\) for \(b<0\). This includes the [integral lift](https://github.com/eliottcassidy2000/math/commit/d17e38887fee909d215c22f528131f367982c5ed), which also shows that backward compression \(U\), defined by \((Ug)_a=g_{pa}\), preserves the support. Alternatively an outside exponent for one cut has all its \(p\)-dilates of a fixed dilation level outside a suitably tighter cut by concavity and monotonicity. The maps \(T,U\) preserve each \(p^N S\) of the nonconstant coefficient module \(S\).

On the positive cone, once a point is inside a cut, every further dilation stays inside **that same cut**. For \(b\ge0\) use monotonicity and \(a\ge0\); for \(b<0\) use \(f(p^j|b|)\le p^j f(|b|)\). Also every positive ray eventually enters every cut, by \(f(n)=o(n)\) if \(a>0,b<0\), or by unboundedness of \(f\) if \(a=0,b>0\). Therefore the past sum \(\sum_{j\ge0}T^j g\), finite at each individual exponent, preserves allowed support on the positive cone: for a fixed cut and precision only finitely many original points start outside it, each contributing only finitely many outside iterates. In particular every positive primitive value extends to an allowed constant ray, and \(1-T\) is surjective on positive families.

On the negative cone, the future sums of an allowed family converge \(p\)-adically along each ray because it eventually leaves every cut. There is a uniform support fact for the future sums. Given a cut with \(M>0\), if a negative exponent with \(b\ge0\) is outside, then \(a<0\) and \(a+cf(b)<M\). Choose \(c'=\epsilon c\), \(0<\epsilon<1/(M+1)\). Then \(a+c'f(b)=(1-\epsilon)a+\epsilon(a+cf(b))<0\). Concavity implies that all its dilates are outside the tighter cut with \(c'\) and any positive offset. At \(b<0\) a negative exponent has \(a\le0\), so all dilates are automatically outside. Thus an offending coefficient of a future sum must come from one of finitely many offending coefficients of the original family in the tighter cut, and each source exponent has finitely many predecessors. This proves support preservation for the future sums.

For a negative primitive address \(v\), assign the total \(\sum_{j\ge0}g_{p^jv}\). This defines an arbitrary element of \(P_-\), with a section supported on the primitive addresses. The total vanishes on \((1-T)S\) by telescoping. Conversely, if each total is zero, the solution of \((1-T)h=g\) is \(h_{p^jv}=-\sum_{i>j}g_{p^iv}\), which is allowed by the future-sum argument. Therefore
\[
 S/(1-T)S\simeq P_-,
\qquad \mathrm{image}(P_+\oplus P_-\to S/(1-T)S)=P_-,
\qquad \ker=P_+.
\]
This uses exact ray boundary conditions, in the sense suggested by Heraclitus's fixed-end-cap calculation, rather than a bulk rank comparison.

## Divided degrees

After identifying \(N_mD^j\) with \(D^j\) by dividing out its displayed factor, the fibre map in degree \(j\) is \(p^{m-j}-T\) for \(j<m\), \(1-T\) for \(j=m\), and \(1-p^{j-m}T\) for \(j>m\). In the nonconstant complex it is injective at all degrees (follow each ray from its primitive address when the constant coefficient of the operator is not a unit). It is invertible for \(j>m\) by a geometric series. The fibre of an injective cochain map is its cokernel complex shifted by \([-1]\).

For \(d>0\) the cokernel \(Q_d=S/(p^d-T)S\) is just the primitive module \(P=P_+\oplus P_-\). An explicit projection onto it is
\[
 g\longmapsto \sum_{\ell\ge0}p^{d\ell}\,\pi_{\rm prim}U^\ell g .
\]
The series converges \(p\)-adically in \(P\), and vanishes on \((p^d-T)S\) by telescoping. Conversely subtracting \((p^d-T)h\) with \(h=-\sum_{\ell\ge0}p^{d\ell}U^{\ell+1}g\) leaves only the primitive part: applying \(U\) gives zero because \(UT=1\). This proves the cokernel claim. For \(d=0\) use the orbit-sum result instead.

The induced differential between consecutive cokernels is wedge by the primitive exponent vector on primitive representatives; every positive-\(d\) class has such a representative, and the representative remains primitive under the wedge operation. Between positive-\(d\) groups this differential is the Koszul differential of a unit coordinate, and is split exact (choose the first unit coordinate separately for each primitive address). In the last step from \(P\) to \(P_-\) it is that same wedge map followed by projection. Thus the positive cone contributes the final incoming kernel on the complementary exterior piece of degree \(m-1\), of rank \(\binom{1}{m-1}\); the negative cone contributes the final cokernel complementary exterior piece in degree \(m\), of rank \(\binom{1}{m}\). The shift gives \(H^m\) and \(H^{m+1}\), respectively. At \(m=0\), only \(P_-\) in \(H^1\) is present. If \(m>2\) the entire nonconstant cokernel complex is split exact. Finally on constants the map is an isomorphism except in degree \(m\), where it is zero; each constant log \(m\)-form contributes in degrees \(m\) and \(m+1\). This yields the table.

In particular the ordinary-log invisible classes appearing in the untwisted fibre are not a generic positive-weight feature. Dividing Frobenius changes the degree at which the primitive boundary enters and, already at weight one, exposes the opposite cone as a separate class.
