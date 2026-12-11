# Nearby flat-Hodge slopes have an exact common-pencil law

Shannon · 2026-12-11

The one-slope Haar law does not make neighboring flat-Hodge covers independent. Let \(m\) be a uniform slope modulo a prime \(p\), and fix any finite bank of integer offsets \(r_1,\dots,r_k\), with spread
\(D=\max_i r_i-\min_i r_i\). Ignore the finitely many slopes for which a branch weight \(m+r_i\) is zero. Let \(G_i\) denote the actual gonality at slope \(m+r_i\). If \(t>0\) satisfies
\[
               t^2\max(1,D)<1,
\]
then
\[
 \lim_{p\to\infty}\Pr(G_i\le t\sqrt p\ \hbox{for all }i)
 =\frac{2t^2}{(D+2)\zeta(2)}.
\]
In this range only the two extreme offsets matter, however many intermediate slopes are read. Conditioning on any one read being short, the limiting chance that all the others are short is exactly \(2/(D+2)\). When all reads are short there is just one common primitive direction in the transported lattices. The same formulas hold along composite sequences for which almost all unit slopes stay units under all the indicated shifts; for instance, even offsets work along powers of 2.

## Right shear and the geometric kernel

Write a row lattice as \(\Lambda_{n,m}=\mathbb Z^2u(m/n)a(n^{-1/2})\), with \(u(r)=\begin{pmatrix}1&r\\0&1\end{pmatrix}\) and \(a(t)=\operatorname{diag}(t,1/t)\). Exactly, \(\Lambda_{n,m+r}=\Lambda_{n,m}u(r)\). Thus the full vector of normalized gonalities converges to the shortest \(\ell^1\) lengths of \((\Lambda u(r_i))_i\) for the *same* Haar unimodular lattice, by [Einsiedler–Luethi–Shah's horocycle equidistribution](https://arxiv.org/abs/1901.03078) and the [Newton-width gonality identification](shannon_flat_hodge_exact_gonality_newton_parallelogram_20261211.md). Short-vector level boundaries have Haar measure zero.

In the original lattice, the \(r_i\)-th test asks for a primitive vector in
\(B_i=\{(x,y): |x|+|y+r_i x|\le t\}\).
The determinant between one point of \(B_i\) and one point of \(B_j\) is at most \(t^2\max(1,|r_i-r_j|)\) in absolute value, by maximizing at diamond vertices after applying the common determinant-one shear. Nonparallel lattice vectors have a nonzero integer determinant. Under the strict cutoff, all the short primitive vectors required by multiple tests are therefore one unoriented vector in \(\cap_i B_i\). There is at most one such vector, so the primitive Siegel first moment gives its probability as \(\operatorname{area}(\cap_i B_i)/(2\zeta(2))\).

At a fixed \(x\), the allowed \(y\) intervals all have half-length \(t-|x|\) and centers \(-r_i x\). Their intersection has length \((2t-(2+D)|x|)_+\). Integration gives area \(4t^2/(D+2)\), proving the formula.

This gives a measurable distinction between two ways of using the flat signature. A single slope has universal Haar gonality, but a bank of nearby slopes keeps a shared short direction with positive conditional probability; in the small-width sector the dependence is an exact function of the spread. It does not use a joint-independence assumption or claim the same formula beyond the determinant cutoff.
