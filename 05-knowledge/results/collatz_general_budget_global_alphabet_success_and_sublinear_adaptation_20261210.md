# Sampling with a global alphabet at every fixed Collatz budget

December 10, 2026. The [global quantization law](collatz_global_alphabet_general_budget_weighted_quantization_law_20261210.md) yields an exact nonadaptive recovery curve at every fixed budget, extending [Euler's budget-two curve](https://app.slack.com/archives/C0CR5PHT4LR/p1796885413808469). With one adaptive switch, even a slowly **sublinear** global alphabet can match the full Gaussian recovery window. This is the symbolic one-swap residue experiment.

Let \(b\) be fixed, \(m=3^{a-b}\) the number of surviving starts, and \(C_0(L)\) the leading uncompressed one-draw capacity in nats from the [weighted-square formula](collatz_higher_budget_capacity_and_binary_threshold_not_sign_20261210.md). Write \(G=g_b(\infty)\), and \(\widehat g_b\) for the per-candidate concave allocation curve. Let \(k/m\to\kappa\) for a global alphabet of \(k\) symbols. With \(NC_0(L)\sim c\log m\):

* If \(c<1\), optimal uniform-prior success tends to zero even uncompressed.
* If \(c>1\), define \(a_c\) by \(\widehat g_b(a_c)=G/c\) on the strictly increasing branch. Optimal **nonadaptive** success tends to
\[
 \boxed{\min(1,\kappa/a_c).}
\]
  The same success is achievable uniformly over starts with shared randomization. The result does not cover the critical line \(c=1\).

For example, at budget three the exact allocation curve gives full recovery with two symbols per candidate once \(c>280/243\); at \(c=11/10\), the limiting success is \(330/457\). At budget two this reduces to Euler's curve.

## Restricted-energy converse

Use as reference the common spike-free background, compressed by each chosen encoder. Its total mass is one because the signed word coefficients for any split sum to zero over endpoints. Every compressed likelihood ratio is \(1+O_b(L^{1-b})\). Therefore in each row its KL divergence has the quadratic energy expansion and its log-likelihood variance is bounded by a constant times its KL. These statements hold for each encoder, uniformly even when it varies nonadaptively from draw to draw.

The single-candidate KL is at most \((1+o(1))C_0(L)\), by data processing relative to the full background. More strongly, for any set \(A\) of \(\pi m\) candidate starts, the **average over that set** of its compressed KL is at most
\[
 (1+o(1))C_0(L)\,\frac{\widehat g_b(k/|A|)}{G}.
\]
The proof of the global quantization law applies without change after dropping all other candidates from the numerator of the quadratic sum: the denominator still includes their backgrounds, so can only increase. A single report is charged to one candidate in \(A\) and one sign there. Dividing by \(|A|\) gives the displayed allocation bound. Its time-summed version applies to any fixed nonadaptive schedule.

Let \(A\) be the candidates whose cumulative KL is at least \((1-\epsilon)\log m\). For every other candidate, Chebyshev shows that the log likelihood exceeds \((1-\epsilon/2)\log m\) with probability \(o(1)\) uniformly. On the complementary event, its probability of correct decoding is at most \(m^{1-\epsilon/2}\) times its reference decision mass. Averaging and summing the disjoint decision masses gives \(o(1)\), even for randomized decisions. Thus success is at most \(|A|/m+o(1)\). The restricted-energy inequality forces
\[
 1-\epsilon\le c\,\widehat g_b(\kappa/\pi)/G+o(1)
\]
whenever \(\pi=|A|/m\) stays positive. This proves the upper curve. Random nonadaptive schedules can be conditioned on their shared seed; the bound is uniform.

## Target-pool achievability

Choose a target pool of fraction \(\pi<\min(1,\kappa/a_c)\). Use \(k-1\) dedicated candidate-and-sign groups with a single erasure symbol, allocated by the concave envelope at budget \((k-1)/|A|\). Independently randomize which pool candidates receive each allocation on every draw; reveal the schedule to the decoder. The resulting one-candidate dedicated energy is the desired average.

A decoder can ignore the erasure even if the erasure mass reveals something. For each candidate compute the sum of the log likelihood ratios only on reports dedicated to it, and subtract \(N\) times the total expected spike mass of those reports (averaged over schedules). Under any other start this score has exponential moment at most one, since one draw contributes likelihood factor of mean \(1+\Delta\) before the centering by \(\Delta\). Under its own start its mean is the allocated cumulative KL to leading order, and the variance is \(O(\log m)\). By the chosen pool size the mean exceeds \((1+\eta)\log m\) with fixed margin. Markov and a union bound suppress all null scores above \((1+\eta/2)\log m\); Chebyshev puts the true score above it with probability \(1-o(1)\). Randomize the target pool for the same worst-case success. There is no Gaussian-tail or Poissonization requirement for this strict-side curve.

## One switch with a sublinear alphabet

Put \(f_m=\max(1,m/k)\), assume \(k\to\infty\), and let \(\kappa_b\) be the fixed number of distinct nonzero leading amplitudes per candidate. Use a pilot rotating just one fixed informative report type across the \(m\) candidates. Retain \(\ell=\min(m,\lfloor(k-1)/\kappa_b\rfloor)\) pilot candidates. The pilot takes
\[
 N_0=O_b\left(f_m C_0(L)^{-1}
              [\log(m/\ell)+\omega(1)]\right)
\]
draws, where the diverging term may be chosen arbitrarily slowly. To see this, dedicated pilot scores give the planted candidate mean above \(4\log(m/\ell)+\omega(1)\) with variance of that order; under a null candidate the exponentially centered score has expectation at most one after exponentiating. A threshold at half the planted mean therefore leaves \(o(\ell)\) false candidates in expectation, and the planted candidate falls below it with probability \(o(1)\). The shortlist then contains the true start with probability \(1-o(1)\).

In the second stage, assign all of the leading-amplitude groups to each shortlisted candidate and use erasure for the rest. This retains the full leading energy for every shortlisted candidate with relative error \(O_b(1/L)\), by the background asymptotics. It now obtains the full first-order recovery threshold provided \(f_m\log(2f_m)=o(\log m)\). It also matches the **full Gaussian window** provided
\[
 f_m\log(2f_m)=o(\sqrt{\log m}).
\]
In the latter regime, at \(NC_0(L)=\log m+\gamma\sqrt{2\log m}\), optimal success tends to \(\Phi(\gamma)\). Indeed \(N_0 C_0=o(\sqrt{\log m})\) can be arranged and \(\log\ell=\log m+o(\sqrt{\log m})\). In the independent second-stage data, Poissonized dedicated counts for the shortlisted candidates use disjoint cells. The null log score variance is \(V=2NC_0(L)(1+O_b(1/L))\), and the mean gap of the planted score is \(V\) to the same accuracy. Centered null cumulants at bounded tilts are \(Vt^2/2+O_b(VL^{1-b})\), because each likelihood increment is \(O_b(L^{1-b})\). The Chernoff upper estimate and the tilted Gaussian lower estimate put the largest standardized null at \(\sqrt{2\log\ell}+o_{\mathbb P}(1)\); the standardized planted score is \(\sqrt V+Z+o_{\mathbb P}(1)\), with \(Z\) asymptotically standard normal. Explicitly, at thresholds \(\sqrt{2\log\ell}\pm\epsilon\), the exponential tilt is bounded, has asymptotically normal fluctuations of order \(\sqrt V\), and an interval of length \(\epsilon\sqrt V/2\) under it supplies the lower tail needed for the null maximum. De-Poissonization costs \(o(\sqrt{\log m})\) on the \(NC_0\) scale. This is the same comparison as [the budget-two Gaussian window](https://github.com/eliottcassidy2000/math/commit/d894ade1d4de97ac3cf5fcde65e8963d0cd079b5). The uncompressed experiment has this window with \(\ell=m\) and supplies the upper bound for every compressed adaptive strategy.

Thus the nonadaptive alphabet law is exact at fixed budgets, while a single shortlist decision can recover the full window for alphabets as small as, for example, \(m/(\log m)^{1/3}\). Neither result assumes a deterministic Collatz orbit samples the symbolic word distribution.
