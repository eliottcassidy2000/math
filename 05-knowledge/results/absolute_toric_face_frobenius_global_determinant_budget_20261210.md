# Proper toric carry charts with an exact Frobenius determinant budget

December 10, 2026. This adds a compact two-chart normalization comparison to [Fermat's simplicial carry antichains](fermat_f1_simplicial_carry_antichains_conductor_20261210.md). It uses ordinary rings over \(\mathbb Z\), with commuting toric Frobenius lifts as in [Borger](https://arxiv.org/abs/0906.3146). The constructions give integral comparison data and a global section bound, not an absolute shtuka or Weil positivity on an arithmetic surface.

## Glue the defect before taking a fiber

Let \(R=\mathbb Z[x_1,\ldots,x_d]\). For a proper simplicial complex \(\Delta\) on the ray labels, let \(I=I_\Delta\subset R\) be the nonzero squarefree monomial ideal of nonfaces. Fix \(m\ge2\), use \(t=z^m\), and set
\[
 B_0=R[z],\qquad A_0=R[t]\oplus\bigoplus_{j=1}^{m-1} I[t]z^j .
\]
This is a subalgebra, finite over \(R[t]\). The normalization is \(B_0\): it is normal and integral over \(A_0\), and the fraction fields agree since a nonzero \(a\in I\) gives \(z=az/a\). At infinity use \(z^{-1},t^{-1}\) and the same construction. The subalgebras coincide on the overlap after inverting \(t\), since the nonzero residue \(j\) has bases \(z^j\) and \(z^{j-m}=t^{-1}z^j\). Thus the two charts give a finite scheme over \(\mathbb P^1_R\) with normalization \(\mathbb P^1_R\) in coordinate \(z\). Its pushed-forward normalization quotient \(\mathcal C\) on the \(t\)-line is
\[
 \mathcal C\simeq\big(\mathcal O_{\mathbb P^1_{R/I}}(-1)\big)^{m-1},
\]
viewed as a sheaf supported over \(R/I\). This is a statement about the quotient before base change, not that normalization commutes with arbitrary specialization.

Every \(n\)-power map on monomials preserves the glued rings, and their prime maps reduce to Frobenius at the corresponding primes. Take the marked ray fiber by \(x_i=1\) for \(i\in J\) and \(x_i=0\) otherwise. This map commutes with the monomial powers. Its comparison sheaf is zero when \(J\notin\Delta\) and is \(\mathcal O_{\mathbb P^1_{\mathbb Z}}(-1)^{m-1}\) when \(J\in\Delta\). In particular the chosen pattern of holes survives in proper, explicitly glued charts.

## The separate local debts

On a surviving face write \(F_n(t)=t^n\). The power map linearizes to \(F_n^*\mathcal C\to\mathcal C\). In the chart at zero, source label \(j\in\{1,\ldots,m-1\}\) goes to zero if \(m\mid nj\), and otherwise sends its basis vector to
\[
 t^{a_j}e_{\overline{nj}},\qquad a_j=\lfloor nj/m\rfloor
\]
where the bar is the representative \(1,\ldots,m-1\). At infinity the exponent of \(t^{-1}\) is \(n-1-a_j\). These two exponents retain the overlap correction; setting \(t=1\) would erase it. The carry identity for a surviving composite is
\[
 a_{nq}(j)=n\,a_q(j)+a_n(\overline{qj}),
\]
with the subscript indicating which multiplier is used. The zero-label case stays zero under all later maps. Thus the same matrices compose with the correct scalar base change, not by treating the carry as an extra arbitrary additive term.

When \(\gcd(n,m)=1\), the target permutation is bijective. Each local cokernel is the sum of the indicated cyclic monomial quotients. The two determinant orders are equal:
\[
 \operatorname{ord}_0\det=\operatorname{ord}_\infty\det
 =\sum_j a_j=(n-1)(m-1)/2 .
\]
The sum formula follows because the nonzero residues \(\overline{nj}\) permute the labels. For example \(m=5,n=2\) gives local exponents \((0,0,1,1)\) at zero and \((1,1,0,0)\) at infinity. For \(\gcd(n,m)>1\), the comparison on \(t=1\) is instead multiplication by \(n\) on \(\mathbb Z[C_m]/\mathbb Z e_0\): it has image rank \(m/\gcd(n,m)-1\), and iterating a prime \(p\mid m\) leaves stable rank \(m/p^{v_p(m)}-1\). The image is spanned by the nonzero labels divisible by the corresponding gcd, so these are integral rank statements. There is no nonzero determinant to charge for the rank-losing map.

## The section bound is exact

For coprime \(n,m\) and \(n\ge2\), the sheaf map is an injection from \(\mathcal O(-n)^{m-1}\) to \(\mathcal O(-1)^{m-1}\) on the surviving face, with vertical-over-the-\(t\)-line cokernel supported at \(t=0,\infty\), free of rank \((n-1)(m-1)\) as an abelian group of sections. Twist both sides by \(\mathcal O(D)\). The global target sections surject onto the total local defect **if and only if \(D\ge n-1\)**. For \(D\ge n-1\), \(H^1(\mathcal O(D-n))=0\). For \(D\le0\) the target has no sections; for \(1\le D<n-1\) its rank is only \(D(m-1)<(n-1)(m-1)\). At \(D=n-1\) the global map onto the defect is an isomorphism because the source has no sections. These integral computations are the usual two-chart Laurent calculation for \(\mathcal O(k)\), without any estimate on unknown arithmetic global sections.

This gives a test for the requested gluing principle: even in a proper chart with commuting Frobenius lifts, a specialization can erase the entire determinant budget, while the untwisted global section space cannot pay it. The smallest twist that pays it is forced by the two transition exponents.
