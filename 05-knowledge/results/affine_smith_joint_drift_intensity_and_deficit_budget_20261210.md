# Joint Smith drift and repair intensity have a capacity law and a logarithmic deficit cost

December 10, 2026. Combines the [programmable bulk mean](artin_smith_programmable_drift_and_independent_brownian_components_20261210.md), [binary duty rigidity](affine_smith_full_residue_binary_duty_clock_capacity_20261210.md), and [independent bulk/endpoint limits](affine_smith_full_residue_bulk_and_endpoint_independence_20261210.md).

Fix \(p,k\), write \(n=d-1\), \(w=k^n/n!\), and tune \(t w\to\tau\in(0,\infty)\). In the deficiency-word orientation underlying the pinned Poisson law, index digits in the rotation-reading direction. Let \(a_j\in\{0,\dots,p-1\}\) be the first digit seen at rotation \(j\), \(\zeta_j\) the rotated fractional residue, and \(L=\lfloor\log_p n\rfloor\). The normalized digit measure is \(G_d=t^{-1}\sum_j a_j/(p-1)\,\delta_{j/t}\); its cumulative distribution is the normalized pinned Smith mean after subtracting the rank-one baseline. Indeed \(\sum_{j<m}\zeta_j\) differs from \(\sum_{j<m}a_j/(p-1)\) by \(O_p(1)\) via the cyclic digit recurrence, and the conditional mean of the rank-one contribution is \(d/2-1+\zeta_j+O_p(d p^{-t})\) by coupling the free \(d-1\) words to continuous uniforms and using the ceiling formula. For continuous uniforms the ceiling error averages to \(1/2\) exactly because the sum modulo 1 is uniform. The conditional endpoint intensity is \(\mu_d=\sum_j V_n(k-1+\zeta_j)\,\delta_{j/t}\).

## Joint capacity

The possible simultaneous weak limits are precisely
\[
 G_d\Longrightarrow g(x)\,dx,\qquad
 \mu_d\Longrightarrow f(x)\,dx,
 \qquad 0\le f(x)/\tau\le g(x)\le1\quad\text{a.e.}
\]
Thus the two objects are statistically independent once centered and randomized, but their deterministic programming is constrained. A unit of local endpoint duty spends a unit of normalized mean digit.

For necessity the binary duty indicator \(b_j\) is bounded by \(a_j/(p-1)\) term by term, and the average difference of \(b_j\) from \(V_n(k-1+\zeta_j)/w\) vanishes by the duty theorem. For sufficiency divide into \(n\) bins, and in each bin write an uninterrupted maximal-digit segment for fraction equal to the bin average of \(f/\tau\). On the remaining fraction realize the required residual mean by rounding cumulative normalized digits to 0 or 1. In that residual segment additionally force one digit to zero every \(L\) positions and at the end; this costs at most \(1/L+o(1)\) in total normalized mean and forbids any length-\(L\) maximal run wholly inside the residual segment. Seams affect \(O(nL)\) duty positions, negligible. The empirical measures have the two target limits by uniform continuity, and the normalized mean paths converge uniformly after integration. An all-zero or all-maximal result can be made canonical by changing one digit. The existing joint stochastic theorem then supplies the Gaussian and Poisson fluctuations centered on the *actual* programmed mean. It is not in general valid to center the Gaussian on the limiting target profile at fluctuation scale.

## Sharp cost on the top-drift face

Write the total digit deficit
\[
 E_d=\sum_j\left(1-\frac{a_j}{p-1}\right).
\]
Every sequence with \(\mu_d\Longrightarrow f(x)\,dx\) obeys
\[
 \liminf \frac{(p-1)L E_d}{t}
 \ \ge\ 1-\frac{1}{\tau}\int_0^1 f(x)\,dx .
\]
In fact, every off-duty position must look ahead fewer than \(L\) places to a nonmaximal digit. A single nonmaximal digit can turn off at most \(L\) starts, and costs at least \(1/(p-1)\). Thus \(t-\sum b_j\le L(p-1) E_d\); binary approximation and \(tw\to\tau\) give the inequality. The same argument works on each fixed arc, up to at most \(O(L)\) sites at its boundaries. In particular if the mean stays within \(O(\sqrt{dt})\) of the maximal mean at its terminal readout, then \(L E_d/t=o(1)\) and any limiting repair intensity must be maximal \(\tau\,dx\). A smaller prescribed intensity is incompatible with a Brownian-scale error around the maximal deterministic mean, even though both targets coexist at first order.

This deficit constant is achievable for any target density \(0\le f\le\tau\) with \(g=1\). Use bins and warm segments with fractions averaging \(f/\tau\) as above. In each cold segment fill with maximal digits except at equally spaced positions a distance \(L\) apart (plus the last position), and place digit \(p-2\) there, the cheapest nonmaximal digit. The interiors of the cold segments contain no length-\(L\) maximal run. The warm segments are on except within \(O(L)\) of a seam. The number of nonmaximal digits is \(t(1-\int f/\tau)/L+O(n)\) after rounding and boundary adjustments, so the displayed inequality is asymptotically an equality. This gives the exact first extra scale on the top-drift face; the proof does not posit a separate noise source for the deterministic deficit.
