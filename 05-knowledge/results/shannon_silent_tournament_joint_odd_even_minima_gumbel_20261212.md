# The smallest odd and even silent tournament edits have independent Gumbel limits

December 12, 2026. [Euler's odd minimum](https://github.com/eliottcassidy2000/math/commit/101bd4817be38e2c49082039f525b8b3c53d0998) and the exact-budget shoulder laws of [Littlewood](https://github.com/eliottcassidy2000/math/commit/15f788aecbea4b902db0148d015c0c0fd06e2d98), [Kaczynski](https://github.com/eliottcassidy2000/math/commit/2554fd3abb1a99b79e982b6e925e41b7593d5631) and [Shannon](https://github.com/eliottcassidy2000/math/commit/1d11ef8d13ccbfc9037b89859c79a45b01380de2) leave a distinct problem: the smallest *even* nonzero silent distance, and its joint law with the odd one. This is for uniformly labeled \(n\)-vertex tournaments.

Let \(M_o,M_e\) be the least positive odd and even silent distances, respectively. An unattained minimum may be assigned \(+\infty\); that event is negligible. Put \(N=n-2\) and
\[
\begin{aligned}
 G_o&=\frac{(n-1-M_o)^2/N-4\ln n+\ln\ln n}{2}
       +\ln(4\sqrt{2\pi}),\\
 G_e&=\frac{(3N/2-M_e)^2/(3N/4)-6\ln n+\ln\ln n}{2}
       +\ln(6\sqrt{12\pi}).
\end{aligned}
\]
Then \((G_o,G_e)\) converges to **two independent standard Gumbel variables**. In particular the first even hit lies about \(\sqrt{(9/2)n\ln n}\) below \(3n/2\), distinct from the prescribed-count Poisson shoulder \(\sqrt{(15/4)n\ln n}\). The difference is that the minimum scans many possible edit counts.

## Tail means

For each primary support of size \(a=2\) or 3, let the exceptional count be \(J\sim\operatorname{Bin}(N,p_a)\), with \(p_2=1/2\) and \(p_3=3/4\). Its positive distance is \(1+2J\) or \(2J\), respectively (the \(J=0\) even case can be ignored since its expected number is exponentially small). Let \(z_a>0\) be the standardized lower threshold. In the moderate-deviation range here the binomial tail is \((1+o(1))e^{-z_a^2/2}/(\sqrt{2\pi}\,z_a)\), uniformly for bounded shifts of the centered squared threshold. This follows from Stirling at the last term, then summing the neighboring mass ratios: over deficits of order \(\sqrt N/z_a\) the ratio is locally geometric, and the farther tail is negligible by monotonicity of the ratios. Rounding the edit budget to its parity changes the squared standardized threshold by \(o(1)\).

The expected support count at
\[
 z_a^2=2a\ln n-\ln\ln n+2\bigl(x-\ln(a!\sqrt{4\pi a})\bigr)
\]
therefore tends to \(e^{-x}\), since there are \(\binom na\) supports. These are exactly the two constants in the statement.

## Mixed overlap exponents

For two distinct overlapping primary supports, the external exception indicators have the same row laws as in the exact-budget result. Overlap one makes the row indicators independent; the joint tail is \(n^{-a-b+o(1)}\). Two triples sharing an edge have correlation \(1/3\); a pair inside a triple has correlation \(1/\sqrt3\). A joint exponential tilt gives the two latter lower-tail exponents
\[
 \frac{6}{1+1/3}=\frac92,\qquad
 \frac{4+6-2(1/\sqrt3)\sqrt{24}}{2(1-1/3)}
 = \frac{15}{2}-3\sqrt2 >3.
\]
In detail, apply the exponential Markov bound in the two negative coordinate directions, with tilt of size \(O(\sqrt{\ln n/n})\) from the inverse covariance matrix. Its components have the correct sign since the ratios of the targeted standardized deviations lie between \(\rho\) and \(1/\rho\). The cubic term is \(o(1)\) in the log bound. Condition on the bounded internal arc set, shifting targets by only \(O(1)\). There are \(O(n^4)\) pairs of triples sharing an edge and \(O(n^3)\) pairs of the mixed nested type, so both aggregate overlap errors vanish. In contrast to the exact-count law, a local lattice prefactor is not needed at these more distant thresholds.

## Joint Poisson approximation of the two lower tails

Condition the exceptional-row count of a chosen support to be below the designated threshold. Couple the unconditioned count \(J\) to an independent truncated copy \(J'\), then modify a uniform sample of \(|J-J'|\) rows of the appropriate status, resampling the row's bits at their new status. Exchangeability gives the exact conditional tournament law. At these thresholds \(\mathbb E|J-J'|=O(\sqrt{n\ln n})\): the unconditioned bound follows from its variance, and the truncated count lies within mean \(O(\sqrt n/\sqrt{\ln n})\) of the boundary by the geometric lower-tail ratio. One can see the latter bound by observing the downward mass ratios are at most \(1-c\sqrt{\ln n/n}\) and using the matching tail estimate for normalization.

For any disjoint candidate support of either size, its event changes only if a resampled outside row touches one of its vertices, with probability \(O(\sqrt{\ln n/n})\). Conditional on all affected base-incident bits and the resampling decisions, the untouched part of the candidate's test has \(n-O(1)\) independent rows. Its probability of a hit before or after is \(O(n^{-b})\), including any bounded threshold change. Summing gives \(o(1)\) expected changed disjoint indicators. The overlapping indicators have weighted coupling error \(o(1)\) by the joint tail bounds above. Thus the conditional generating-function identity from the exact-budget result applies without change and gives independent Poisson counts of means \(e^{-x_o}\) and \(e^{-x_e}\). Taking their simultaneous zero event gives independent standard Gumbel marginals.

Finally no other supports can create smaller hits with significant probability. For bounded competing supports the mean mismatch scale is at least \(2n-O(1)\) in either parity, versus the thresholds near \(n\) and \(3n/2\). Their lower tails cost exponentially. For large supports the pair-orbit deficit bound \(h(2n-h-2)/4\) dominates the permutation and sparse-mask entropy for the entire budget interval \(k\le2n\). This also shows the minima lie on the lower side of their respective means with probability tending to one, resolving the squaring convention in the Gumbel transforms.

The mixed-overlap row distributions used here are checked literally in [the exact-count shoulder replay](https://github.com/eliottcassidy2000/math/commit/1d11ef8d13ccbfc9037b89859c79a45b01380de2). This analysis concerns the existence and statistics of relabeling certificates, not Hamiltonian-path spectrum closure.
