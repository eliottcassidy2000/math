# Joint contact poles recover the persistent root multiplicity vectors

[Hardy's capped trie](https://github.com/eliottcassidy2000/math/commit/d19c0efec1146160c2512c49f8af8b367245dc13) separates finite from infinite contact for one polynomial. The same separation yields a joint valuation law for an arbitrary polynomial bank. Its positive poles record *exactly* the multiplicity vectors of the common or individual rational roots. As an application, the pole loci for pairs of translated polynomials detect exact differences of rational roots, even if at finite precision there are many false shared branches. This is a local version of the distinction between target-shift correlation and individual mass in [Pollock's critical-factor calculation](https://github.com/eliottcassidy2000/math/blob/190f950f67c90fb1be9e283c857bfd1517d1ede4/05-knowledge/results/pollock_icosahedral_critical_factor_integer_shift_correlations_20261211.md).

Let \(K\) be a nonarchimedean local field, \(w\) its valuation with \(w(\pi)=1\), and \(Q\) its residue cardinality. Let \(f_1,\dots,f_k\in \mathcal O_K[X]\) be nonzero. Write \(w(f(x))\) for the vector of valuations, and \(Z(T)=\int_{\mathcal O_K}T^{w(f(x))}\,dx\) for its generating function, with Haar probability measure and multi-index notation. Any root in \(\mathcal O_K\) has measure zero; its infinite valuation poses no issue. Let \(\mathcal R\) be the set of distinct integral \(K\)-rational roots of the bank. At \(r\in\mathcal R\), put
\[
 m_r=(\operatorname{ord}_{X=r}f_i)_i,\qquad
 c_r=\left(w\!\left((f_i(X)/(X-r)^{m_{r,i}})(r)\right)\right)_i .
\]
In particular \(m_r\ne0\), and zero entries in the vector indicate in which polynomials the point is not a root.

**Exact separation.** For all sufficiently large integers \(N\), a polynomial \(P_N\) with nonnegative rational coefficients satisfies
\[
 Z(T)=P_N(T)+(1-Q^{-1})Q^{-N}
       \sum_{r\in\mathcal R}\frac{T^{c_r+Nm_r}}{1-Q^{-1}T^{m_r}}. \tag{1}
\]
The positive polar locus is precisely the union of \(T^{m_r}=Q\) in \(\mathbf R_{>0}^k\). These hypersurfaces recover the set of distinct \(m_r\)'s, including all joint multiplicities, but do not claim to label individual roots from the global law. If one instead measures over the separate residue balls, the poles recover the vector in each isolated rational-root ball. Nonrational roots affect \(P_N\), the onset precision \(N\), and the offsets \(c_r\), but **cannot create a new positive pole**.

## Proof by separating the finite caps

In a splitting field, on \(\mathcal O_K\) each nonrational root \(\alpha\) has an integral best approximant \(a_\alpha\) by compactness and a finite cap \(R_\alpha=w(a_\alpha-\alpha)\). The contact identity
\(w(x-\alpha)=\min(w(x-a_\alpha),R_\alpha)\) holds even at equality, by optimality. The same argument covers a rational root outside \(\mathcal O_K\) using its best integral approximant, since that contact is constant. Choose \(N\) larger than all finite caps and all pairwise contacts between distinct roots of \(\mathcal R\), using \(N\ge1\) if both lists are empty. Then outside the disjoint depth-\(N\) balls about \(\mathcal R\), the whole vector is constant on each depth-\(N\) address; summing gives \(P_N\).

Inside the ball about \(r\), all root factors other than \(r\) have constant contact, because the \(K\)-rational contact distances and the finite caps are below \(N\). Thus the valuation vector is \(c_r+j m_r\) on the shell \(w(x-r)=j\), of mass \((1-Q^{-1})Q^{-j}\) for \(j\ge N\). Summing the geometric series proves (1). This is explicit for mixed fields and banks of univariate polynomials; it does not need a resolution of singularities. For the related one-variable tree algorithms, see [Zúñiga-Galindo's split algorithm](https://arxiv.org/abs/math/0205527) and [the deterministic univariate algorithm of Dwivedi and Saxena](https://www.cse.iitk.ac.in/users/nitin/papers/IZF.pdf).

To see that positive poles cannot cancel, use \(T_i=\exp(u_i)\). Each denominator vanishes on the affine hyperplane \(m_r\cdot u=\log Q\). Distinct \(m_r\) give distinct hyperplanes with this fixed nonzero offset, even if proportional. At a generic point of any one hyperplane, the numerators for that hyperplane are all positive and all other denominators are nonzero. Thus there is a nonzero simple pole along a dense open subset of each hyperplane. Recover \(m_r\) from the normal normalized by the common offset. This proves the statement about the polar locus as a union of hypersurfaces; at an intersection it is understood as the locus where no analytic extension to a neighborhood exists.

## Two precise observations about shifts

Take \(f_1=f(X)\), \(f_2=f(X+h)\), \(h\in\mathcal O_K\). There is a pole with both coordinates in its exponent vector positive **iff** \(h=r'-r\) for integral rational roots \(r,r'\) of \(f\). Its exponent pair gives their multiplicities. In particular a pair of rational-root-free polynomials can share arbitrarily close branches without ever giving a mixed pole. For explicit finite extinction, if the pair has no common root, then
\[
 \min(w(f_1(x)),w(f_2(x)))\le
 \max\bigl(\max_{T^\nu\text{ in }P_N}\min_i\nu_i,\;
           \max_{r\in\mathcal R}\min_{i:m_{r,i}=0}c_{r,i}\bigr)
\]
for \(k=2\), omitting empty maxima. This is a bound obtained from the joint law, not from either marginal alone. The exact test is just the largest minimum of the actually attainable exponent vectors (which can be read off the same rational expression).

For a small check that keeps Hardy's false branch: \(X(X^2-3)\) and \(X(X^2-5)\) over \(\mathbf Q_2\) have
\[
 Z_3(T)=\tfrac12T+\frac{T/4}{1-T/2},
 \qquad
 Z_5(T)=\tfrac12T^2+\frac{T/4}{1-T/2}.
\]
The different odd-branch extinction is visible in the polynomial parts, and the genuine root has the same pole in both. As a joint check take \(f=X^2(X-1)\), \(h=1\); the rational roots of the bank are \(-1,0,1\) with joint multiplicity vectors \((0,2),(2,1),(1,0)\). Of their three pole hypersurfaces only \(T_1^2T_2=Q\) is mixed. Thus joint tails retain a precise overlap readout that neither marginal carries.
