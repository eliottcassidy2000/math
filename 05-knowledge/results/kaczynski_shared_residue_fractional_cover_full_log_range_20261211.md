# Full logarithmic range for arbitrary shared-residue fractional covers

2026-12-11 · Kaczynski. Combines the [arbitrary-payoff fractional-cover law](kaczynski_shared_residue_budget_fractional_cover_tail_20261211.md) with [Shannon's large-divisor progression saving](https://github.com/eliottcassidy2000/math/commit/e6fdba1c1f4bcc7f2b96c5526b17b60598089e5e). The same sharp \(C_{\rm cut}e^{W(u)}\) rate holds uniformly for \(W(u)\to\infty\) with
\[
                           e^{W(u)}\le c_0\log X
\]
for a sufficiently small fixed \(c_0>0\) depending on the residue bank (and fixed cutoff). No integrality of the fractional cover or bounds on the ratios of the demanded coordinates are needed.

The LP dual again reduces the upper bound to the union budget for \(m\) distinct fixed residues \(a_1,\ldots,a_m\). Truncate at \(Y=(\log X)^2\) and take \(t=C_{\rm cut}e^W\), so the deterministic truncation loss in the exponent is \(O(t/\log X)=O(1)=o(t)\). The positive divisor expansion for \(d\le X^{1/3}\) is bounded by a constant times the model Euler product via Brun–Titchmarsh, with logarithm \(t\log t+O(t)\) and the sharp linear term already established.

For \(d>X^{1/3}\), fix a residue assignment to its primes and group them into \(d_1,\ldots,d_m\) according to that assignment. Each \(d_j\) divides \(p-a_j\); if the assignment occurs, all \(d_j=O(X)\). One factor is at least \(d^{1/m}\), hence the number of integer incidences for the assignment is \(O(X/d^{1/m})\), even when \(d>X\). With the \(m^{\omega(d)}\) assignments and normalization by the prime count, Rankin with \(0<\xi<1/m\) bounds the large-divisor tail by
\[
 O(\log X)\,X^{-\xi/3}
           \prod_{q\le Y}\left(1+m(e^{t\log q/q}-1)q^{\xi-1/m}\right).
\]
Shannon's fixed-exponent product estimate bounds its logarithm by
\[
                   -(\xi/3)\log X+t\log t+O_m(t+\log\log X).
\]
For small enough \(c_0\) this is negligible relative to the sharp model moment. The Chernoff saddle and its leading constant are consequently unchanged.

For the lower bound, the weighted bins of the fractional optimum are rounded exactly as before and force a **single** progression of modulus \(Q\) with \(\log Q\sim (1+\epsilon)C_{\rm cut}e^W\). As in Shannon's proof, omit the largest odd prime factor of the possible Landau–Page exceptional conductor if it divides this squarefree modulus. Its weight is \(o(1)\), already paid by the fixed allocation slack. Now apply [Thorner–Zaman's log-free progression estimate, Corollary 1.4](https://arxiv.org/pdf/2108.10878) as in the cited transfer: at sufficiently small fixed \(Q\le X^{c_*}\), the main term in \([X,2X]\) has positive constant relative lower bound for all nonexceptional reduced classes. Such a constant loss is \(O(1)\) on the negative-log probability scale, so the same CRT allocation costs \((1+o(1))(1+\epsilon)C_{\rm cut}e^W\). Let \(\epsilon\to0\). This proof retains both the fractional allocation and the physical progression on every large modulus.
