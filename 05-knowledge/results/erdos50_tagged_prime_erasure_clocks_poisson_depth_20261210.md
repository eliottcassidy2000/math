# Tagged denominator labels have independent Poisson erosion clocks

2026-12-10. Resolves the critical scale inside the [typical erasure frontier](erdos50_canonical_denominator_erasure_cutoff_and_continued_fraction_records_20261210.md). At an unconditioned prefix there is usually no selected source in a fixed multiplicative neighborhood of the critical size. Tagging such a source gives the nondegenerate transition, including the hierarchy of deeper prime-power contacts.

Work under fixed odds tilt \(\theta>0\). Let \(p_{j,N}\) for \(1\le j\le J\) be finitely many distinct tagged primes with \(p_{j,N}/N\to a_j>0\), conditioned to be selected. Ignore the tagged primes themselves when counting targets (otherwise a forced congruence can create a trivial initial hit). For each marker \(j\) and each fixed integer depth \(\ell\ge1\), count selected primes \(r\equiv1\bmod p_{j,N}^{\ell}\) by their **index in the entire selected-prime sequence**, divided by \(N^\ell\).

**Limit.** For any finite list of distinct marker-depth pairs these target processes converge jointly to independent homogeneous Poisson processes, with rate \(a_j^{-\ell}\) for pair \((j,\ell)\). In particular the first target index divided by \(p_{j,N}^\ell\) converges to a unit exponential, jointly independently across the finite list. At depth one this is the erasure time of the tagged denominator label, apart from excluded forced hits. At higher depth it is the first witness of that depth on one outgoing edge (not the sum of valuations across many targets). The rates in **index time** do not depend on the odds tilt \(\theta\).

## The deterministic clock

For scaled time \(s>0\) set \(Y_{\ell,N}(s)=\exp\exp(sN^\ell/\theta)\). Counting the selected primes through this deterministic size has expectation \(sN^\ell+O(1)\) by Mertens and variance \(O(sN^\ell)\) by independence. Conditioning the finitely many tags changes these by \(O(1)\). Hence the random count divided by \(N^\ell\) converges uniformly in probability to \(s\) on every bounded positive time window, by Chebyshev at finitely many mesh points and monotonicity. We can first prove limits in deterministic time \(s\), then pass to actual selection index.

## Poisson law on each progression and no common targets in the limit

For a fixed interval \((s,t]\subset(0,\infty)\), the expected number of selected targets for \((j,\ell)\) in its deterministic prime window is
\[
  (1+o(1))\,\frac{\theta}{\varphi(p_{j,N}^\ell)}
  \bigl(\log\log Y_{\ell,N}(t)-\log\log Y_{\ell,N}(s)\bigr)
 \longrightarrow \frac{t-s}{a_j^\ell}.
\]
This follows by partial summation from the individual modulus consequence of [Bombieri–Vinogradov](https://doi.org/10.1112/S0025579300005313): all moduli are polynomial in \(N\), while even \(\log Y_{\ell,N}(s)\) is exponential in \(N^\ell\). Its error after summation is negligible compared to the displayed main term. Replacing \(\theta/(r-1+\theta)\) by \(\theta/r\) costs a negligible square-reciprocal sum.

At equal depth, two distinct tags could share a target only in the combined progression of modulus \((p_{j,N}p_{k,N})^\ell\). Its expected target count on a bounded positive interval is \(O(N^{-\ell})\) by the same estimate. At different depths, their deterministic windows over any compact subset of positive scaled times are disjoint for all sufficiently large \(N\). Thus with probability \(1-o(1)\) none of the finite marked lists have shared target sites on such intervals. After discarding those possible shared sites, all marks count disjoint sets of independent Bernoulli primes, whose maximal probabilities tend to zero. The independent Poisson limit follows by the finite-bin generating functions, or their Laplace form for bounded compact tests. This independence is a statement about separated scales: the exact deeper congruence events are nested within the shallower ones at the same unscaled time.

To include the first event, let \(s\downarrow0\). For any one modulus \(m=p_{j,N}^\ell\), the integer progression below \(\exp(\sqrt m)\) gives reciprocal mass \(O(m^{-1/2})\); from there to \(Y_{\ell,N}(s)\) the one-modulus prime bound summed dyadically yields \(O((1+\log\log Y_{\ell,N}(s))/m)=O(s)+o(1)\). Thus no atoms are lost at time zero in the limit. Transfer to selected index using the deterministic-clock comparison. This supplies actual dependence information for finite tagged sources without asserting anything about conditioning on an exceptional totient value.
