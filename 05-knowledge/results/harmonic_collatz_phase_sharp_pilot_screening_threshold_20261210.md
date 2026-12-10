# The sharp pilot cost for one-switch phase recovery

December 10, 2026. [Euler's one-switch procedure](https://app.slack.com/archives/C0CR5PHT4LR/p1796885451034459) removes the [nonadaptive critical-window penalty](harmonic_collatz_phase_critical_alphabet_recovery_curve_20261210.md) when k/m has a positive limit. The pilot admits a sharp threshold even when k/m tends to zero. It also identifies how small the alphabet can be while screening with negligible cost on the Gaussian recovery scale.

In the symbolic budget-two channel let k→∞, k=o(m), and choose a list size s→∞ with s=o(m). The pilot uses nonadaptive k-ary reports; the list can depend on all pilot reports. The sharp threshold, for retaining the uniform true start with probability tending to one, is
    N_* = (108 m⁴/k) log(m/s).
For N≥(1+ε)N_* this probability tends to one; for N≤(1−ε)N_* it cannot tend to one. The achievability can also be made uniform in the true start via shared randomization of candidate labels.

## Converse by the list uncertainty

For a list of size at most s with error probability e and a uniform parameter, condition on whether the list misses the parameter. This gives
    I(parameter; pilot) ≥ (1−e)log(m/s)−log 2.
For each prescribed draw the [global alphabet energy bound](harmonic_collatz_phase_global_alphabet_information_law_20261210.md) gives uniform-prior mutual information at most (1+O(1/m)) k/(108m⁴). The pilot information is at most the sum of these one-draw informations, since observations are conditionally independent given the parameter. If reports are scheduled by a shared seed, first condition on it; the seed itself has no information. Comparison gives the stated necessary threshold. This converse does not rule out nonzero success below that threshold, just success tending to one.

## Achievability by rotating both signs

At each draw report both sign groups for p=floor((k−1)/2) candidate labels, and erase all other observations. Rotate the chosen block of p labels cyclically through all m starting positions, so each candidate is exposed in fraction p/m of the draws, up to a discrepancy at most m. For its + and − groups the raw backgrounds are 12m+O(1) and increments are ±4; all other report cells (including erasure) have laws independent of that candidate. Thus the candidate score under its null, when centered, has variance
    v = (1+o(1)) Np/(27m⁴)
      = (1+o(1)) Nk/(54m⁴).
This follows by applying log(1+d/B)=d/B+O(m^(−2)) to each observed sign and summing over exposed draws. Exposure discrepancies are negligible: at the claimed threshold each candidate is exposed Θ(m³ log(m/s)) times. Center each score by its own known null mean. Under the planted candidate the mean gap is v(1+o(1)) and variance is O(v). Under all other starts the null cumulant function for an individual score at bounded t is v t²/2+o(v); the Taylor argument is the same as in the [Gaussian-window proof](harmonic_collatz_phase_swap_gaussian_sampling_window_20261210.md), or follows directly from independence of draws and the O(1/m) score increments. Null scores need not be independent for this screening argument.

With N≥(1+ε)N_*, choose fixed θ<1 sufficiently close to one that θ²(1+ε)>1. The planted score exceeds θv with probability tending to one by Chebyshev. Each null exceeds it with probability at most exp(−θ²v/2+o(v)) by the exponential inequality. Since v/2≥(1+ε+o(1))log(m/s), the expected number of such nulls is o(s); by Markov the top s scores include the true start with probability tending to one. This proves the upper side of the threshold.

## When one switch keeps the full Gaussian window

Take s=floor((k−1)/2), leaving room to report both signs for every listed candidate in the second stage. If
    (m/k) log(m/k) = o(sqrt(log m)),
the sharp pilot above costs o(m³ sqrt(log m)) draws. Also log s=log m−o(sqrt(log m)), so on the independent second-stage data the full Gaussian profile Φ(t) survives at total N=54m³(log m+t sqrt(2log m)). Conditional on a correct pilot list, the second-stage priority rules and score distribution depend only on its size, not its labels. The full uncompressed experiment bounds performance from above. For example k≫m log log m/sqrt(log m), with k=o(m), suffices.

Conversely this condition is necessary for a procedure that insists on shrinking to a list of size O(k) with probability tending to one using a *nonadaptive pilot of negligible critical-window length*, by the pilot converse. It is not asserted to be necessary for arbitrary multistage adaptive methods. All observations are from the symbolic residue channel.
