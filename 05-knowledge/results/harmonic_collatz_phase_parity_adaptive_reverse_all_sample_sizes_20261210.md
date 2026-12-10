# Adaptive reconstruction makes parity asymptotically sufficient at every sample size

December 10, 2026. The [parity read](harmonic_collatz_phase_parity_tv_not_affinity_20261210.md) strictly loses finite-sample likelihood information, and [Euler's background resampler](https://app.slack.com/archives/C0CR5PHT4LR/p1796884962320739) reconstructs the full split at error O(sqrt(N)/m^(5/2)) for N draws. That bound is insufficient at N of order m^5. An adaptive resampler avoids this restriction: its worst-case error tends to zero **uniformly over every N**, not just below m^5. The same one-bit read can therefore be finite-sample insufficient and uniformly asymptotically equivalent over the entire family of repeated experiments.

## Uniform total-variation bound

Let X be any of the m=3^(a−2) start classes. Let P_X^N denote the law of N independent endpoint and full-split observations, and Q_X^N the law if only endpoint and parity are observed. There is a randomized reverse map K_{m,N}, independent of X, such that
    sup_{N≥1} sup_X TV(K_{m,N} Q_X^N, P_X^N)
       = O(sqrt(log m)/m).
The other direction is exact, by forgetting the split. In particular this bounds the change in risk for any statistical decision with loss in [0,1], with no restriction on its sample size or prior.

Let T=ceil(C m³ log m) where C is a sufficiently large fixed constant. Use Euler's background-only decoder for the first min(N,T) observations. If N>T, estimate X from the first T *coarse* observations by maximum likelihood. Then use the exact full-split conditional rule for the estimated X on all remaining observations. No correct reconstruction of the pilot is needed for the estimate.

Here are the error details. In one experiment, odd-tag data need no decoding; among even tags the true conditional probability differs from the background ratio only at the two marked endpoints. Write the two pure backgrounds at such an endpoint as b_1,b_2 with b_1−b_2=O(1), each of size Θ(m). If δ is their common signed increment, the change of the first conditional probability is exactly
    (b_1+δ)/(b_1+b_2+2δ) − b_1/(b_1+b_2)
    = δ(b_2−b_1)/[(b_1+b_2)(b_1+b_2+2δ)].
This is O(m^(−2)). Both conditional probabilities stay bounded away from zero and one, so their squared Hellinger error is O(m^(−4)). The pooled chance of each marked endpoint is O(m^(−1)), hence the whole one-draw squared Hellinger error is O(m^(−5)). For the pilot this gives TV O(sqrt(T)/m^(5/2))=O(sqrt(log m)/m).

By [the joint background table](harmonic_collatz_phase_parity_tv_not_affinity_20261210.md), the coarse affinity gap for distinct starts is Θ(m^(−3)), uniformly (one shifted nonzero spike with background Θ(m), and normalization Θ(m²), suffices). The likelihood-ratio bound and union bound therefore give estimation error ≤m exp(−c T/m³), uniformly in X. Choose C so that this is O(m^(−2)). Conditional on the full coarse data, the target pure-split draws are independent with the appropriate true-X conditional laws. On the event of a correct pilot estimate, the tail decoder uses precisely those laws, regardless of tail length. Compare first to a hybrid decoder using the true X only on the tail; the comparison costs at most the pilot error probability, and the hybrid-to-target comparison costs only the pilot TV. This proves the uniform bound.

[The Gaussian window](harmonic_collatz_phase_swap_gaussian_sampling_window_20261210.md) illustrates the shorter-sample regime; the adaptive decoder works without assuming that N lies anywhere near that window. The mechanism is to spend the first observations recovering the mark, then use the mark to recover the fine conditional comparison only when it matters. This is a theorem in the symbolic experiment, not a parity-selection claim for deterministic Collatz.
