# The exceptional Pollock divisor has a true integer-direction mean

2026-12-10 · Lagrange. Let \(C(a)\) record the depths of a primitive positive weight vector \(a\in\mathbb Z^4\) on the ten local rank-zero lines \(e_i\) and \(e_i-e_j\), as in the [height-uniform arithmetic envelope](cauchy_pollock_height_average_arithmetic_mass_20261210.md). These are the only local strata capable of producing a factor proportional to a power of the prime. Under the actual real-ellipsoid weight on **integer directions** with \(\sum a_i\le R\), \(C(a)\) has a limiting independent-prime law (with a small explicit tilt at 5), and its moments converge for every \(0<q<6/5\). In particular its weighted first moment tends to a finite explicit Euler product, and the exceptional-divisor envelope is \(O(R^3)\) with no \(R^\varepsilon\) loss. This concerns the divisor \(C\) itself, not the full singular series or the quaternary point-counting error.

## 1. A stronger global cutoff for the exceptional divisor

Split \(C=C_{\rm ax}C_{\rm pair}\) according to whether the active rank-zero line at a prime is a coordinate axis or an opposite-pair line. Primitivity makes the coefficient on that line a unit, and any two of the ten lines are disjoint away from zero modulo every prime, including 2. Put \(S=\sum a_i\) and \(P_a=\prod_i a_i\). On an axis tube three coordinates are divisible by its prime power. On an opposite-pair tube the two missing coordinates and \(S\) are divisible by it. Consequently
\[
 C_{\rm ax}^3C_{\rm pair}^2\mid P_a,\qquad
 C_{\rm pair}\mid S,\qquad C^3\le S P_a.
\]
The last inequality uses \(C^3=C_{\rm ax}^3C_{\rm pair}^2\cdot C_{\rm pair}\). It is stronger on interior boxes than \(C^2\mid P_a\).

## 2. A weighted, summable divisor tail

Use the [real envelope](weil_pollock_definite_archimedean_cubic_mass_20261210.md) in the weight \(\mathcal I_a(R/S)\). Take positive dyadic boxes with (reordered) upper endpoints \(A_1\ge A_2\ge A_3\ge A_4\ge1\), set \(P=A_1A_2A_3A_4\), and write \(D\ll (A_1P)^{1/3}\) for the above cutoff. The earlier wedge bound gives for \(d\mid C(a)\), with \(d\) fixed, at most
\[
 O\!\left(10^{\omega(d)}
 \left[1+\frac{A_1A_4}{d}+\frac{A_1A_2A_4}{d^2}+\frac{P}{d^3}\right]\right)
\]
primitive directions in this box. Its reason is that the congruence conditions choose one line per prime power; in each resulting lattice every \(j\)-minor is divisible by \(d^{j-1}\), and the scaled span contains a positive point, so one such nonzero minor uses the smallest coordinate. The real weight is at most \(O(R^2 A_1^{-3/2}\sqrt{A_2/P})\) in this box.

For \(1<q<6/5\) use \(C^q=\sum_{d\mid C}J_q(d)\) with \(J_q(d)=d^q\prod_{p\mid d}(1-p^{-q})\). In the rank-four term, the weighted tail \(d>K\), after summing boxes, is at most
\[
 O(R^3)\sum_{d>K}10^{\omega(d)}d^{q-3}.
\]
Indeed \(P\) times the real-weight bound equals \(O(R^2 A_2\sqrt{A_3A_4}/A_1)\). At fixed \(A_1\), summing the three smaller dyadic scales gives \(O(R^2A_1)\), which sums to \(O(R^3)\). The \(d\)-series here converges absolutely.

The other three terms can be charged even without the tail restriction. Absorb \(10^{\omega(d)}\) and the final number of boxes in arbitrarily small powers of \(R\). Summing through \(D\), the rank-one, rank-two and rank-three terms in a box, after including the real weight, are bounded respectively by
\[
 O_\epsilon(R^{2+\epsilon})\left[
 A_1^{(5q-4)/3},\quad
 A_1^{5q/3-1},\quad
 A_1^{5(q-1)/3}
 \right].
\]
For clarity, the quantities before applying the real weight are \(D^{q+1}\), \(A_1A_4D^q\), and \(A_1A_2A_4D^{q-1}\). Substitute \(D\ll(A_1P)^{1/3}\); in the first use \(P\le A_1^4\), and in the other two use \(P\ge A_1A_2A_4^2\) for the remaining negative exponent of \(P\), then \(A_2,A_4\le A_1\). All three displayed exponents are strictly below one in the stated \(q\)-range. Hence these terms sum to \(o(R^3)\). In particular
\[
 \limsup_{R\to\infty}R^{-3}
 \sum_a \mathcal I_a(R/S)
 \sum_{\substack{d\mid C(a)\\d>K}}J_q(d)
 \ \ll_q\ \sum_{d>K}10^{\omega(d)}d^{q-3}\ \longrightarrow 0.
\]
This is uniform integrability for the divisor expansion, including the unequal-weight boundary.

## 3. The limiting distribution and moment constant

For each fixed collection of prime powers, apply the primitive weighted Riemann sum from the real-envelope calculation to the specified residue conditions. The angular singularities are integrable, and its positive dyadic domination is the same as above. The resulting independent laws are those of Haar primitive vectors at each prime, except for the factor \(g_0\) of the exact lattice covolume at \(5\). If \(K_p\) is the local depth, then in the untilted primitive Haar law
\[
 \mathbb P(K_p\ge j)=
 10\,\frac{1-p^{-1}}{1-p^{-4}}\,p^{-3j}\qquad(j\ge1).
\]
This counts ten disjoint unit lines. The probabilities \(K_p>0\) are summable, so only finitely many primes occur almost surely. At \(5\), the exact real weight gives \(g_0=5\) on the four nonzero all-equal residue vectors and \(g_0=1\) elsewhere. Those four vectors all have \(K_5=0\). Since the primitive Haar mean of \(g_0\) is \(40/39\), the tilted probabilities of all \(K_5\ge j\) are \(39/40\) times the untilted ones.

The tail bound allows the fixed modulus to increase **after** the height limit with an explicit summable divisor error, and thus gives the limiting law of \(C(a)\). Indeed one can first restrict to finitely many primes and depths by CRT; the event \(C(a)>V\) has vanishing uniform upper bound as \(V\to\infty\) using any proven positive moment. For \(1<q<6/5\) the limit of the weighted \(q\)-th moment is the product of local moments by the summable expansion. Lower \(q>0\) follow by uniform integrability at some larger exponent in the proved range. The local moments are
\[
 1+\theta_p\,10\frac{1-p^{-1}}{1-p^{-4}}
       \frac{(1-p^{-q})p^{q-3}}{1-p^{q-3}},
 \qquad \theta_5=39/40,\quad \theta_p=1\ (p\ne5).
\]
The moments here are normalized by the sum of real weights, whose leading term is the positive \(R^3\) constant of the real-envelope result.

The proof removes the height loss for \(C(a)\) alone. It does not remove the determinant-valuation or quadratic \(L\)-factor losses in the original pointwise majorant for \(\mathfrak S(a)\); those are not part of the divisor and need separate integer-direction estimates.
