# One pinned word gives independent Brownian bulk and Poisson repairs

December 10, 2026. The [quenched rank-one fluctuation](artin_rank_one_fixed_full_residue_quenched_mean_clt_20261210.md) and the [pinned endpoint process](affine_smith_full_residue_extrema_and_typical_phase_20261210.md) come from the *same* digits. They are asymptotically independent, not just separately universal. An exact carry telescoping identity also gives a short proof of Euler's Brownian extension without a martingale carry approximation.

## Statements

Fix \(p\), let \(d,t\to\infty\), and pin any nonzero full output word. Let \(B_d(x)\), \(0\le x\le1\), be the sum of the first \(\lfloor tx\rfloor\) rank-one length contributions, centered by their conditional means and divided by \(\sqrt{dt}\). Then uniformly over pinned words, with no relative growth assumption,
\[
 B_d\ \Rightarrow\ \sigma_p\, W,\qquad
 \sigma_p^2=\frac{p+1}{12(p-1)}
\]
for standard Brownian motion \(W\).

Now take rank \(d-s\) with \(1\le s=o(d)\), and tune \(tV_d(s)\to a\in(0,\infty)\) as in the [endpoint law](affine_smith_endpoint_simplex_cap_crossover_20261210.md). For a deterministic pinned output word let \(\zeta_i\) be its rotated **deficiency** residues divided by \(p^t-1\), and \(w_i=V_{d-1}(s-1+\zeta_i)\). If \(\sum_i w_i\delta_{i/t}\) converges to a finite measure \(\mu\), then jointly
\[
 (B_d,\ \text{rank-}(d-s)\text{ repair process})\
 \Rightarrow\ (\sigma_p W,\ \operatorname{PRM}(\mu)),
\]
with the two entries **independent**. The same holds with any deterministic site marks for which the corresponding finite intensity measures converge, for example \(v_i=\lambda(1-\zeta_i)\) for typical pinned words. A programmable spatial pattern, even an atomic one, cannot bias the bulk Brownian path after exact word centering.

## A direct functional limit from telescoping

Use the ordinary, noncomplemented digits for this step. At column \(i\) let \(S_i\) be the digit sum of the first \(d-1\) rows, \(b_i\) the last input digit, \(a_i\) the pinned output digit and \(C_i\) the cyclic carry. The exact identity is \(S_i+b_i+C_i=a_i+pC_{i+1}\). Thus the sum of the first \(k\) centered rank-one contributions \(d-1-C_i\) is
\[
 -\frac{1}{p-1}\sum_{i<k}(S_i-\mathbb E_R S_i)
 -\frac{1}{p-1}\sum_{i<k}(b_i-\mathbb E_R b_i)
 +\frac p{p-1}\big(C_k-C_0-\mathbb E_R(C_k-C_0)\big).
\]

Here expectations are conditional on the pinned word. Under that conditioning, the first \(d-1\) **raw** input words have density proportional to \(1+\mathbf 1_{\{\text{last residue}=0\}}\) against their independent uniform law on \(\{0,\dots,p^t-1\}\) per word: only zero has two representatives. Under the independent law the exceptional event has probability \((1-q^{-(d-1)})/(q-1)=O(q^{-1})\), \(q=p^t\), for the specified nonzero output residue. This follows by convolution of the uniform counting measure on \(\mathbb Z/(q-1)\) plus an extra mass at zero. The free array is therefore \(O(q^{-1})\) in total variation from independent raw digits, irrespective of \(d\). Also the mean of any one digit differs from its unpinned mean by \(O_p(q^{-(d-2)})\), by the same residue formula for the remaining \(d-1\) words. Substituting unpinned means in the first two centered sums changes the normalized path by \(O_p(\sqrt{dt}\,q^{-(d-2)})=o(1)\). The last row has the same marginal as any chosen free row by exchangeability, and so its digit path differs in law from a single raw uniform word by \(O(q^{-1})\). Its maximum centered partial sum is \(O_{\mathbb P}(\sqrt t)\), negligible on the \(\sqrt{dt}\) scale. It need not be independent of the free rows.

Finally the carry at any site is the sum of the \(d-1\) normalized free rotated words plus a bounded correction (last coordinate minus pinned residue). The free words are jointly near independent in total variation, and in their independent law each rotated reading is bounded by 1. A Hoeffding bound at each position and a union bound over the whole circle give 
\(\max_i|C_i-\mathbb E_R C_i|=O_{\mathbb P}(\sqrt{d\log(t+1)}+1)\). Use the one-row mean estimate to compare the free-independent and actual centers; the carry correction is bounded. The \(O(q^{-1})\) error for the full array is paid just once, not once per site. Consequently the normalized boundary term tends to zero uniformly over \(k\). We are left with the independent-digit partial sum \(-\sum_{i<k}(S_i-(d-1)(p-1)/2)/((p-1)\sqrt{dt})\). Its functional CLT follows from the bounded independent digit CLT (or grouped column innovations with uniform fourth moment divided by \(d^2\)). The per-digit variance is \((p^2-1)/12\), giving \(\sigma_p^2\).

## Why the same digits do not couple the limits

In the independent raw free array use a real exponential tilt by any fixed linear combination \(Z_d\) of finitely many free Brownian path evaluations. This still leaves all input digits independent. Each digit's likelihood ratio is \(\exp(O_p((dt)^{-1/2}))\), with the constant depending only on that fixed linear combination. Couple the original pinned repair event to a local hit of the free array via exact deletion of the forced coordinate. As in the endpoint proof, truncate to \(L=\lceil4\log_p(t+d)\rceil\) digits. Single-hit windows and neighboring pairs of windows use respectively at most \((d-1)L\) and \(2(d-1)L\) digits. Hence their tilted probabilities differ from the untilted probabilities by a factor
\[
 \exp\big(O(L\sqrt{d/t})\big)=1+o(1)
\]
uniformly, *including at sites whose repair rates are exponentially small*. At endpoint tuning \(t\) grows faster than every fixed power of \(d\) and \(\log t=O(d\log d)\), so this error tends to zero. The same estimate applies to the thin threshold-bracketing events (also local), whose total probability is already \(o(1)\) by the density bound for sums of uniforms. Thus this change of measure preserves total intensity, small neighboring-pair mass and the independence of disjoint truncated windows. The Poisson block proof, including deterministic site marks, is unchanged under the tilt.

For a nonnegative continuous test \(f\) on the repair space, write \(N_d(f)\) for its integral against the local repair process. The exact tilted-measure identity
\[
 \mathbb E\,e^{Z_d-N_d(f)}
   = (\mathbb E\,e^{Z_d})\,\mathbb E_{\mathrm{tilted}}e^{-N_d(f)}
\]
therefore has a limit equal to the Gaussian mgf times the Poisson Laplace functional. This identifies all joint finite-dimensional laws; tightness of the two marginals gives joint convergence of the path and process. Transfer back to the pinned raw array by its total variation comparison and the carry telescoping error in probability. For deterministic repairs with marks, all arguments are still on the same free digit windows, since a pinned mark has no additional digit randomness.

The two readings are therefore compatible without discarding either one: a global rank-one reading aggregates ordinary digit fluctuations, while the endpoint reading picks out rare local windows. The quantitative separation is that tilting the global reading changes each such window by only a multiplicative \(1+o(1)\).
