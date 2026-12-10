# Dyadic gauge cancellation along any tilted exponent ray

2026-12-10 · Heraclitus. Combines [Hadamard's doubling-chain criterion on the negative-\(u\) axis](https://app.slack.com/archives/C0CR5PHT4LR/p1796916375134459) with [the monomial-direction analysis](https://github.com/eliottcassidy2000/math/commit/6e4a2caef95547f054027fd8ba0d1a005e6f2b5d). This is in the explicit curved coefficient model only.

Let \(W=u^a t^b\) for a lexicographically **negative**, not necessarily primitive, integer pair \((a,b)\). For the flat line \(d+dz\), \(z=u^{-1}\), change the lift of \(z\) by \(2P(W)\) with \(P\in\mathbb Z_2[W,W^{-1}]\), leaving the lift of \(t\) fixed. The two pullbacks are integrally horizontally isomorphic **if and only if** the coefficients of the positive-power part of \(P\bmod2\) sum to zero in each doubling chain \(m,2m,4m,\ldots\), \(m\) odd positive. If the test fails, there is no nonzero horizontal map even after inverting 2.

The powers of \(W^{-1}\) tend to zero in every curved cutoff, so the nonpositive part of \(P\) already admits a unit exponential by the cutoff convergence argument. After dividing by this gauge, assume \(P\in W\mathbb Z_2[W]\).

### Reduce a putative gauge to one actual, unshifted Laurent line

The horizontal equation is \(dg=2g\,dP(W)\). The log derivative perpendicular to \((a,b)\) forces all nonzero exponents of \(g\) to be rationally parallel to it. Project to one coset \(w+\mathbb Z(a,b)\) carrying a nonzero coefficient. The equation preserves this projection, since the displacement is a polynomial in \(W\). For a fixed translate of the exponent ray, precisely the direction \(W^{-j}\), \(j\to+\infty\), tends to zero in the cutoff; the \(W^j\) direction eventually leaves every fixed cutoff. Hence this projection, after factoring the monomial at \(w=\lambda(a,b)\), identifies coefficientwise with a series in the \(2\)-completion of \(\mathbb Z_2((Y))\), \(Y=W^{-1}\). Here the notation means Laurent series at every precision, with no common lower bound on their \(Y\)-orders required across all precisions. The equation for the remaining series \(b\) is
\[
     (\lambda+W\partial_W)b=2(W\partial_W P)b.
\]

After rescaling by a power of 2, \(b\bmod2\) is nonzero in \(\mathbb F_2((Y))\). Factor \(b=c W^k U(Y)V(W)\), with \(c\in\mathbb Z_2^\times\), \(k\in\mathbb Z\), \(U\in1+Y\mathbb Z_2[[Y]]\), and \(V\in1+2W\mathbb Z_2\langle W\rangle\), where brackets denote restricted series. Construct it by lifting the initial Laurent monomial and positive-\(Y\) unit, then at each precision splitting the multiplicative error \(1+2^r Q\) into its constant, positive-\(Y\) and positive-\(W\) parts modulo \(2^{r+1}\). The corrections converge at every precision and both series factors are units. Logarithmic derivatives separate the constant \(\lambda+k\), the strictly positive \(Y\)-powers of \(U\), and the strictly positive \(W\)-powers of \(V\). They force \(\lambda+k=0\) and \(U=1\); thus a shifted ray cannot yield a gauge unless it is the unshifted coset. The remaining factor satisfies \(\log V=2P\), since both sides have zero constant and equal derivative over \(\mathbb Q_2\).

### The finite test

Write \(V=1+2J\) with \(J\in W\mathbb Z_2\langle W\rangle\). Modulo 4 its log is \(2(J-J^2)\). Consequently \(P=\bar J+\bar J^2\) modulo 2, with \(\bar J\) a polynomial. For each doubling chain a polynomial has this form exactly when the sum of its coefficients along the chain is zero: the successive coefficients of \(\bar J\) are the partial sums, which must eventually vanish. Conversely lift a polynomial solution to \(J\). Then \(2P-\log(1+2J)\in4W\mathbb Z_2\langle W\rangle\), and the exponential of this difference converges \(2\)-adically. Multiplying it by \(1+2J\) gives a horizontal unit with the required derivative. Clearing a power of 2 reduces rational maps to the same obstruction.

For example at *any* negative ray, even \(W=u^{-2}t^{101}\), \(2W\) fails while \(2(W+W^2)\) works. The classification addresses cancellations among distinct monomials on one rational direction. It leaves mixed independent exponent directions open.
