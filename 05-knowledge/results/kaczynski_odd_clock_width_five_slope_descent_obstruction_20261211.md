# The width-five integral slope line does not descend to the rationals

2026-12-11. [The compressed transfer Smith law](kaczynski_odd_sliding_clock_smith_singular_projection_20261211.md) and [binary stabilization](kaczynski_odd_sliding_clock_mod_two_rank_stabilizes_20261211.md) let Euler and [Hadamard](hadamard_odd_clock_local_binary_and_dyadic_decoder_20261211.md) split the stable and delayed reads over \(\mathbb Z_2\) at all depths. There is a sharp distinction between that local splitting and a rationally defined marked line. Already at width five the rank-one delayed projection generates a nontrivial **cubic** number field inside \(\mathbb Q_2\). The full comparison matrix remains integral over \(\mathbb Z\), so keeping that matrix rather than splitting it retains a genuinely global object.

## The exact six-dimensional matrix and the marked place

Use lexicographic canonical path colors \(0,1,2\), grouped into allowed active-slot rewiring pairs. In order, the six paired-sum basis vectors have constituent words
\[
 (00121,00122),\ (01021,01022),\ (01120,01122),\
 (01201,01202),\ (01210,01212),\ (01220,01221).
\]
The compressed matrix in this basis, using columns as inputs, is
\[
 C=\begin{pmatrix}
 0&0&1&0&0&0\\
 0&0&0&0&1&0\\
 0&0&0&0&0&1\\
 0&1&0&1&0&0\\
 1&0&0&1&0&0\\
 1&1&0&0&0&0
 \end{pmatrix}.
\]
For a direct construction, each source pair contributes the two constituent matchings after rotation; a constituent that becomes forbidden contributes zero, and each allowed one sends one coefficient to the pair containing it. The first six traces of \(C^k\) are \(1,1,7,5,11,13\); Newton's identities or the displayed matrix give
\[
 p(X)=\det(XI-C)=(X-1)(X^2+1)(X^3-X-2).
\]
The cubic has no rational root (the only candidates are \(\pm1,\pm2\)). Let \(\alpha\in\mathbb Z_2\) be its unique root in \(2\mathbb Z_2\), lifting the simple zero root mod 2. The equation \(\alpha(\alpha^2-1)=2\) shows \(v_2(\alpha)=1\). Every other eigenvalue is a 2-adic unit: in the cubic the remaining factor reduces to \((X+1)^2\), and the other two factors are unit-root as well. Thus the selected eigenline is one dimensional and uniquely identified by the delayed read.

If a \(C\)-invariant rational line gave this local line, the action on it would be multiplication by a rational scalar, contradicting \(\alpha\notin\mathbb Q\). More precisely the projector is
\[
 P_{\mathrm{delay}}=\frac{(p(X)/(X-\alpha))(C)}{p'(\alpha)} .
\]
All roots are simple, so this is the projection onto the \(\alpha\)-eigenspace. Its coefficients and entries are integral at the marked 2-adic place: \(p'(\alpha)\) is a unit. Conversely \(\operatorname{tr}(CP_{\mathrm{delay}})=\alpha\), so its entries generate exactly \(\mathbb Q(\alpha)\) over \(\mathbb Q\). Merely changing the prime over 2 can exchange which cubic conjugate is selected; the rational cubic block cannot be replaced by the two local slope pieces without marking a place.

## A precision-dependent rational height cost despite an integral matrix

Suppose \(T\) is any rational \(6\)-by-\(6\) matrix, with entries in \(\mathbb Z_2\), agreeing with \(P_{\mathrm{delay}}\) modulo \(2^n\). This condition does not require \(T\) to be a projector or commute with \(C\). Write \(T=U/B\) with \(U\) integral, \(B\) odd positive, and \(M=\max(B,\max_{ij}|U_{ij}|)\). Then \(\operatorname{tr}(CT)=a/B\), with \(|a|\le9M\), since \(C\) has nine entries equal to one. Its difference from \(\alpha\) has valuation at least \(n\). Hence the nonzero integer
\[
 a^3-aB^2-2B^3
\]
is divisible by \(2^n\), and its absolute value is at most \(740M^3\). Consequently \(M\ge(2^n/740)^{1/3}\). In particular no bounded-height family of rational marked projectors represents the exact delayed lift. This is a lower bound within the stated rational-mark model, not a construction or height theorem for absolute shtuka.

There is no such cost in the **local integral decoder**. For any width, begin on the compressed module with \(S_0=C^e\), where \(e\) is a positive order of the binary unit block. The mod-two zero block is literally zero and the other block is invertible; hence \(S_0\) is its binary unit projector. Iterate the integral polynomial \(S_{k+1}=3S_k^2-2S_k^3\). On the true unit block this squares the error from the identity, and on the delayed block it squares the error from zero. Each step doubles the known 2-adic precision; all comparisons remain polynomials in the same matrix. At width five \(e=8\), as follows from the displayed matrix (or the unit factor \((X+1)^5\) mod 2). The output thus computes the split locally without a finite-height rational split; those goals are genuinely different.
