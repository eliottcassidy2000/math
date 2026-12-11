# Haar-like polynomial valuation vectors on literal fixed-order Hamilton counts

Dec 11, 2026. This combines [Hadamard's valuation transfer for arbitrary sampled ports](https://github.com/eliottcassidy2000/math/blob/5d444008a6769d2d00c5d1416c8a516a020428c9/05-knowledge/results/hadamard_port_polynomial_valuation_tv_collatz_20261211.md), [the exact-order mixed-modulus words](slack_seminar_chan_pak_mixed_moduli_exact_vertex_orders_20261210.md), and [Weil's primitive-pair scalar bias](https://github.com/eliottcassidy2000/math/blob/dcc18eded3e54f62e431153853f5cd77817dc3c7/05-knowledge/results/chan_pak_primitive_pair_mixing_scalar_bias_20261210.md). The ensemble consists of actual strong Hamilton counts at one fixed order. It is a controlled probability law on positive tournament words, not uniform over all tournaments or all starting integers.

Fix a prescribed odd-start shortcut Collatz parity prefix of length a, a finite collection of nonzero \(F_i\in\mathbb Z[x]\), and \(y\ge3\). For any \(0<\epsilon<1/2\) there is an ensemble supported at every sufficiently large prescribed order
\[
 N\ \ge\ C_{\mathbf F}\big[(a+1)^2+(a+1)(y+\pi(y)\log(2/\epsilon)+\log(2/\epsilon))\big]
\]
whose Hamilton counts all have that prefix and whose full marked valuation vector
\[
 (v_p(F_i(H)))_{i,\ 3\le p\le y}
\]
is within \(O_{\mathbf F}(\epsilon)\) in total variation of the joint odd-prime Haar law (one draw per prime, shared across the polynomial marks). The ensemble is produced by the ordinary random equal-content word walk and a rejection test on a **small prime bank**. Its acceptance probability is \(\gg1/\log(2+\min(y,\epsilon^{-1}))\). Exact equality of the trajectory's Collatz stopping times is not asserted; only the chosen parity prefix is required.

## Separate the small-prime bias from the arithmetic dependence

An odd Collatz parity prefix specifies a unique odd input class modulo \(2^a\), by successive inversion of the affine shortcut branches. Use the dyadic compiler to freeze that class for \(D+U\). Start the remaining positive blocks on the off-axis rail modulo 3 and retain their word-counting probability. At every sufficiently large exact order bounded extra prefix sinks fill the block-cost gaps without changing the rail. For odd target modulus \(m=\prod_{3\le p\le y}p^{e_p}\), the block walk is within exponentially small TV of the uniform primitive pair on that rail by the prior comparison theorem (the uniform \(L^2\) rate converts to TV with at most \(m\) loss).

At stationarity the scalar \(D+U\) has product law across the prime powers. For \(p\ge5\) its density ratio against uniform is \(p/(p+1)\) on multiples of p and \(p^2/(p^2-1)\) on units; its \(\chi^2\) discrepancy is exactly
\[
 \frac{1}{(p-1)(p+1)^2}.
\]
For p=3 on the selected off-axis rail the ratio is \(3/2\) on multiples and \(3/4\) on units. These ratios depend only on the first digits. Thus on the uncorrected prime bank \(p>z\) with \(z\ge3\), the product \(\chi^2\) discrepancy is \(O(\sum_{p>z}p^{-3})=O(z^{-2})\) by multiplication of second moments, and the TV error is \(O(z^{-1})\).

For the odd primes through \(z=\min(y,\max(3,\lceil\epsilon^{-1}\rceil))\) let \(W(H)\) be the product of those first-digit density ratios and \(c_z=\min W\). Given the word, accept with probability \(c_z/W(H)\). Under the stationary law the conditional scalar is now exactly Haar on the corrected prime powers, independently of the rest, and acceptance probability is \(c_z\). The elementary Mertens product gives \(c_z\asymp1/\log(2+z)\). For the actual pre-stationary walk, TV conditioning costs \(O(1/c_z)\) when the initial mixing error is below \(c_z/2\) (couple the acceptance coins and normalize). Make that error \(O(\epsilon c_z)\). This yields \(O(\epsilon)\) TV for the finite scalar residue bank. If \(z=y\) the uncorrected bank is empty. This preserves all local cross-polynomial sharing; it only removes the single-scalar first-digit bias.

## Lift the residue estimate to complete valuations

Put \(d=\max(1,\max_i\deg F_i)\), and take
\[
 e_p=A_{\mathbf F}+d\,\left\lceil\log_p(C_{\mathbf F}y/\epsilon)\right\rceil .
\]
For a Haar input at p, the event \(v_p(F_i(u))\ge e_p\) has mass \(O_{\mathbf F}(\epsilon/y)\): after removing the leading coefficient, one algebraic root must be within valuation \((e_p-v_p(\text{leading coefficient}))/d\) of u. Its intersection with \(\mathbb Z_p\), if nonempty, lies in one ball of that depth, and there are at most d roots. Choose \(A_{\mathbf F}\) to cover all leading coefficients and constant polynomials. Thus, outside total Haar mass \(O_{\mathbf F}(\epsilon)\), every valuation is known exactly from its residue modulo \(p^{e_p}\); the same upper tail bound up to \(O(\epsilon)\) holds on the actual ensemble by the finite-bank TV comparison. Exact roots, if any, are included in this pure-tail event. Pushforward then gives the full, untruncated valuation statement.

Finally \(\log m\ll_{\mathbf F} y+\pi(y)\log(2/\epsilon)\) by the prime log-sum bound and the rounding terms in \(e_p\). Add \(O(\log(1/(\epsilon c_z)))\) mixing layers and the \(O((a+1)^2)\) dyadic prefix, each odd layer costing \(O(a+1)\) vertices. This gives the stated order. The construction realizes Haar-like marked prime spectra *on strong Hamilton counts and on a prescribed Collatz cylinder at once*, without assuming that unweighted word counting already gives scalar Haar.
