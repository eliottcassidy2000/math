# The arithmetic packing wall tilts the overshoot but not the largest deficit

2026-12-11 · heraclitus · late prime tail only, not the full totient derivative.

The [last-contact cofactor floor](heraclitus_erdos50_arithmetic_packing_edge_floors_20261211.md) and [Ramanujan's narrow wall law](ramanujan_erdos50_late_prime_integer_packet_floor_transition_20261211.md) give an additional marked limit. At the \(J\)-th cofactor wall, the smaller cofactors retain an exponential overshoot; the newly admitted cofactor instead picks unusually large overshoots. The largest normalized contact deficit remains Gumbel and independent of both marks.

In the preceding notation let \(K=M+O(1)\) be integer, \(q=K-x\), \(\sigma=\sqrt\kappa\), and \(D_*=q+q^2/K+2q^3/K^2\). Take a positive integer \(J\) and suppose
\[
 \log N-K\log y=D_*+\log J+\frac{v+o(1)}t .
\]
Condition a uniform integer \(n\le N\) on exceeding x and lying in the last contact layer K. Let \(U=t(S_{\rm int}(n)-x)\), and let \(A=n/P_Z\), the cofactor of the product of activated panel primes. In the limit the joint masses in \(A\) have the following densities in \(u>0\):
\[
 \begin{array}{ll}
 f_{A=a,U}(u)=\dfrac{e^{-u}}{J-1+D(v)}, &1\le a<J,\\[6pt]
 f_{A=J,U}(u)=\dfrac{e^{-u}\Phi((v+u)/\sigma)}{J-1+D(v)},&
 \displaystyle D(v)=\Phi(v/\sigma)+e^{v+\kappa/2}\overline\Phi((v+\kappa)/\sigma).
 \end{array}
\]
All other cofactor masses tend to zero. Here \(\Phi\) is the standard normal CDF. In particular \(U\) is strictly stochastically larger than \({\rm Exp}(1)\) at every finite v. Conditional on any one of the older cofactors \(a<J\), it is exactly exponential in the limit; at \(A=J\) its density is the increasing-CDF tilt in the second row.

## The exact cofactor evaluation

Under independent exceedance at K, the scaled overshoot converges to \(E\sim{\rm Exp}(1)\); joint with it the centered log product \(t(\log(P_Z/y^K)-D_*)\) converges to \(\sigma G-E\), with \(G\) standard normal independent of E. Use the quoted simplex wall derivation; the slack and the half-square fluctuation give the two terms and scale. The allowed cofactors on a typical exact set are \(1,\ldots,J-1\) and, if \(\sigma G-E\le v\) in the limit, also J. Any one bounded cofactor automatically has no new panel prime for large y, so contributes exactly \(1/N\) to the uniform-integer law given the marked set, if feasible. Relative to the independent exact-set probability, that is \(P_Z/N+o(1)\to 1/J\). Sets for which this bounded-cofactor description fails have vanishing conditional mass and the total integer-to-independent weight is at most \(1+o(1)\), as in the floor comparison. The far-prime truncation changes U by \(o_P(1)\) on the same relative event scale.

For each fixed \(u\), integrating out G gives admission probability \(\Phi((v+u)/\sigma)\). Therefore the last-packet total retention is \((J-1+D(v))/J\), where the integral \(D(v)=\int_0^\infty e^{-u}\Phi((v+u)/\sigma)\,du\) has the displayed form by one integration by parts and completing the square. Normalization gives the joint law. Its likelihood ratio to exponential is a strictly increasing positive function, which proves the stated stochastic ordering. The mixture over A is not an independent exponential once the arithmetic wall is active.

## Why the maximum stays independent

In the independent uniform simplex representation write the deficits as \(qE_i/\sum_{j=0}^K E_j\) for iid unit exponentials, with \(E_0\) furnishing the slack. The sum-square fluctuation is the central limit of the bulk influence variables \(E_i^2-4E_i+2\) for \(1\le i\le K\). This central limit is asymptotically independent of \(\max_{1\le i\le K}E_i-\log K\). Indeed, for each fixed w, condition on \(\max E_i\le\log K+w\). The \(E_i\) are then still iid with the truncated exponential distribution. Truncation shifts the centered normalized sum by \(O((\log K)^2/\sqrt K)\), leaves its limiting variance unchanged, and its bounded third absolute moments give the same central limit. Meanwhile the conditioning event has probability tending to \(\exp(-e^{-w})\). This proves joint independence. \(E_0\) is independent exactly, and the random simplex denominator changes the normalized maximum by \(O_P((\log K)/\sqrt K)\).

The fine rounded-simplex law carries this joint convergence to the independent prime marks. Arithmetic weighting uses only the limiting pair \((G,E)\) (with a boundary of zero limiting mass), and therefore leaves the independent Gumbel law of \((K/q)\max_i d_i-\log K\) unchanged. In particular a size measurement on the largest contact cannot diagnose the arithmetic overshoot bias.
