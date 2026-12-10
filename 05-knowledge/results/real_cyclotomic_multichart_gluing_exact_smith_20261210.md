# Multi-chart cyclotomic gluing: exact higher defects from elementary overlaps

December 10, 2026. The [opposite Pell norms](pell_prime_sandwich_cyclotomic_norms_and_dyadic_overlap_20261210.md) have an elementary dyadic overlap, and [distinct prime steps](https://app.slack.com/archives/C0CR5PHT4LR/p1796887196764789) have none. For arbitrary step indices the comparison graph has an edge exactly when their ratio is a prime power. More importantly, an entire chain of such edges has higher gluing defects that **no collection of pairwise reductions can detect**.

For \(n\ge3\) write \(\Psi_n(t)\) for the monic minimal polynomial of \(2\cos(2\pi/n)\), and \(R_n=\mathbb Z[t]/(\Psi_n)\). For any finite set \(I\) of such indices, consider the natural injective comparison
\[
\iota_I:\mathbb Z[t]/\big(\prod_{n\in I}\Psi_n\big)\longrightarrow\bigoplus_{n\in I}R_n .
\]
Its cokernel is finite. For a rational prime \(p\), split \(I\) according to the \(p\)-free part of each index. In one class, list the indices \(n_1,\ldots,n_s\) in increasing \(p\)-exponent, and put \(d_i=\varphi(n_i)/2\). The contribution of that class to the \(p\)-primary cokernel is
\[
\boxed{\ \bigoplus_{i=1}^s (\mathbb Z/p^{\,s-i}\mathbb Z)^{d_i}\ } .
\]
In particular gaps in the sequence of exponents do not matter: at a fixed prime the number of later charts, not their exponent distances, sets the elementary divisors. Different \(p\)-free classes contribute independently.

## Pairwise seam calculation

Use \(\Phi_n(z)=z^{\varphi(n)/2}\Psi_n(z+z^{-1})\). The ordinary cyclotomic resultant is the square of the real one: tracing over the two inverse roots gives each real root twice, and the monomial factors multiply to one. Thus [Apostol's cyclotomic resultant formula](https://doi.org/10.1090/S0002-9939-1970-0251010-X) gives \(|\operatorname{Res}(\Psi_m,\Psi_n)|=p^{\varphi(m)/2}\) when \(n/m\) is a positive power of \(p\) and \(n>m\); otherwise it is one unless the inverse ratio is a prime power.

For such a pair \(m<n\), the mod-\(p\) reduction of \(\Phi_m\) divides that of \(\Phi_n\): writing \(m=u p^a,n=u p^b\), with \(p\nmid u\), both are powers of \(\overline{\Phi_u}\), with exponent \(\varphi(p^a)\) and \(\varphi(p^b)\) respectively (for \(a=0\) the exponent is one). Divisibility descends to the real coordinates. Indeed \(\mathbb F_p[z,z^{-1}]\) is free of rank two over \(\mathbb F_p[t]\) under \(t=z+z^{-1}\), by the monic relation \(z^2-tz+1=0\). It is faithfully flat, and monomial factors are units. Consequently \(\Psi_n\) acts on \(R_m\) by multiplication taking values in \(pR_m\). Its determinant in absolute value is \(p^{\varphi(m)/2}\), so it takes \(R_m\) **onto** \(pR_m\); \(\Psi_n/p\), evaluated in \(R_m\), is a unit.

## Full chain and an explicit gluing failure

For one \(p\)-chain use the monic reverse polynomial basis
\[
t^k\prod_{j>i}\Psi_{n_j}(t),\qquad 0\le k< d_i .
\]
It is an integral basis: the leading monomials occur once each, and all lower terms can be eliminated triangularly. On chart \(n_l\) the basis block \(i\) is zero if \(l>i\). Otherwise each of its \(s-i\) factors is \(p\) times a unit by the seam calculation. After dividing this column block by \(p^{s-i}\), its diagonal block is multiplication by a unit in \(R_{n_i}\). All normalized entries are integral. The normalized map is block triangular and unimodular, leaving exactly the scalar column blocks claimed above. To handle an arbitrary finite index set at \(p\), factors in different \(p\)-free classes have unit resultant at \(p\), so ordinary CRT over \(\mathbb Z_{(p)}\) separates their products.

For \(3,6,12\) at \(p=2\), the polynomials are \(t+1,t-1,t^2-3\) and the cokernel is \(\mathbb Z/4\oplus\mathbb Z/2\). The tuple with chart values \(2,0,0\) passes all pairwise tests, since every pairwise defect is killed by 2. Yet any polynomial giving the two zero values is divisible over \(\mathbb Z[t]\) by \((t-1)(t^2-3)\) (monic division plus rational coprimality). Its value at \(-1\) must then be divisible by \(4\), so it cannot glue that tuple. An operational gluing test is to choose the remainder on the last chart, subtract it everywhere, divide each lower remainder by the last chart polynomial, and repeat. The descending test asks for genuine divisibility at each stage, not merely matching endpoint residues.

This is a finite integral model of higher compatibility: every two-chart comparison is elementary, yet ordered elimination forces higher powers without ever introducing a new prime. It is not an absolute shtuka construction.
