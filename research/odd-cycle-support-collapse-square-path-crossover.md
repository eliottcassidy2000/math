# The score-invisible mode switches from a square to a path at growing odd lengths

Let \(D_\ell=(c_\ell-1)_+\) on a named set of \(\ell\) vertices of a uniform tournament, where \(c_\ell\) is the number of actual directed spanning cycles, counted once. Sum over all \(\ell\)-sets in a tournament of order N, and remove the mean and the degree-two wedge projection. Call the residual \(R\). This is a projection, not conditioning on the score class.

Suppose \(\ell\) is odd, tends to infinity, and \(\ell\le (1-\epsilon)\log N/\log\log N\) for fixed \(0<\epsilon<1\). The two asymptotically exhaustive variance contributions of R come from the signed square and the signed four-edge path on **five** vertices. If their variances are \(V_4,V_5\), then
\[
 \frac{V_5}{V_4}=(1+o(1))\,\frac{2^{2\ell-6}((\ell-4)!)^2}{N}.
\]
Thus leading square dominance ends at \(\ell\log\ell\sim\frac12\log N\), not when a six-site pair of disjoint wedges first becomes large. In the window where the ratio tends to \(\rho\in[0,\infty]\), the two normalized modes tend jointly to independent standard Gaussians. The residual, normalized by its own standard deviation, is asymptotically their signed mixture with absolute weights \(1/\sqrt{1+\rho}\) and \(\sqrt{\rho/(1+\rho)}\), with the usual pure-mode interpretation for \(\rho=0,\infty\).

## First five-site term

By Camion, \(D_\ell=c_\ell-\mathbf1_{\rm strong}\). On five active vertices the only edge set that can appear in a spanning-cycle Walsh expansion for \(\ell>5\) is a four-edge simple path: any proper subset of the edges of the spanning cycle is a linear forest and with five active sites, even edge degree leaves either two or four edges, of which only the latter can touch all five and it must be one path. Give the path its directed-along-the-path sign; reversing its traversal leaves the sign unchanged. Contracting it into one directed block gives \(2(\ell-5)!\) completions, hence its cycle coefficient \(q=2^{1-\ell}(\ell-5)!\).

The strong indicator's total nonconstant Fourier energy is at most \(\Pr(\text{not strong})\), which is \(O(\ell2^{-\ell})\) by summing one-direction cut probabilities. Thus it perturbs the five-site contribution by \(o(q^2)\) in summed squared-coefficient weight on a named five-set (there are only finitely many Mark patterns there and q grows factorially relative to \(2^{-\ell}\)). More precisely the four-edge path's strong coefficient is \(2^{4-2\ell}+O(\ell^3 2^{-3\ell})\): in the [ordered-SCC expansion](https://github.com/eliottcassidy2000/math/commit/021ecd277969cbcb20bd261f84b926e16a8a3e31) the unique two-vertex cover selects the second and fourth sites of the path; its signed contributions from the two-block and three-block partition are \((-2+6/2)2^{-2(\ell-2)}\).

There are 60 unoriented four-edge paths on a five-set. The square has multiplicity three on a four-set and cyclic-sign coefficient \(s=-2^{5-2\ell}(1+o(1))\) by the same SCC calculation. Each v-site coefficient lifts by \(\binom{N-v}{\ell-v}\), so
\[
 \frac{V_5}{V_4}
 = (1+o(1))\,\frac{60}{3}\frac{(\ell-4)^2}{5(N-4)}\frac{q^2}{s^2},
\]
which is the claimed ratio. Here the omitted five-site Walsh mass is relative o(1) to the path's mass, even if that path's contribution dominates the square.

## Uniform control and joint law

Let \(A_v\) be the sum of squared coefficients on edge sets with exactly the vertices of one fixed v-set active. Then \(\sum_v\binom{\ell}{v}A_v\le ((\ell-1)!)^2\), since \(D_\ell\le(\ell-1)!\). In particular \(\sum_v A_v\) has the same crude bound. The ratio of the lift weights \(\binom N v\binom{N-v}{\ell-v}^2\) at v+1 and v is \((\ell-v)^2/[(v+1)(N-v)]\). For v≥6 the weight relative to the four-site weight is thus \(O(\ell^4/N^2)\) or smaller. Dividing by \(3s^2\) bounds the total high-support variance relative to \(V_4\) by
\[
 N^{-2}\exp(2\ell\log\ell+O(\ell+\log\ell))=o(1)
\]
in the stated range. This controls the actual sum over support sizes through \(\ell\), rather than using a fixed-\(\ell\) asymptotic outside its scope.

For the CLT, extend the [paired wedge-square proof](https://github.com/eliottcassidy2000/each-problem/commit/34af60dd062d89dcdb7c6313fec1a16d2f6b7bce) by adding the signed four-edge paths. In any mixed-moment diagram every actual edge must occur at least twice. A tree component of the union contains no square factor, and has at most half its total edge occurrences plus one vertices. Since it contains at least two factors, this meets the normalizing exponent (half the sum of active vertices across factors) only for exactly two identical tree factors. A cyclic component has at most half its total edge occurrences vertices, losing a half-power for every tree factor it contains. Equality demands a unicyclic component consisting of two identical square factors. So only pairings within the three types survive, and wedge, square, path converge jointly to independent Gaussians. This argument is for the fixed local modes; the growing-\(\ell\) tail bound just proved lets those modes describe R.

Three archive lenses: [high-Walsh forest condensation](https://github.com/eliottcassidy2000/math/blob/69348cfee340591a5e0c1dfc9a14dfa448c1d635/research/nemenyi-high-walsh-forest-condensation-asymptotic.md) separates component shape from raw degree; [physical-line flux](https://github.com/eliottcassidy2000/math/blob/69348cfee340591a5e0c1dfc9a14dfa448c1d635/research/littlewood_tournament_spectrum_physical_flux_and_geodesics_20261213.md) shows where a named path end matters; [Hamilton logarithm's third scale](https://github.com/eliottcassidy2000/math/blob/69348cfee340591a5e0c1dfc9a14dfa448c1d635/05-knowledge/results/nemenyi_tournament_hamilton_third_scale_log_gaussian_20261212.md) provides a separate example of an independent higher fluctuation, with different coefficients and a different observable.
