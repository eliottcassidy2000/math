# A low-information prefix sets the adaptive Gaussian alphabet scale

December 10, 2026. [Gauss's adaptive sieve](collatz_phase_adaptive_sublinear_alphabet_sieve_20261210.md) recovers the full Gaussian sampling curve with k≫m/sqrt(log m) reports at budget two. [Euler's reverse-KL converse](https://app.slack.com/archives/C0CR5PHT4LR/p1796885536960839) concerns the order of total sample cost. Cutting off a short, weakly informative prefix gives its complementary critical-scale statement: if k≪m/sqrt(log m), success tends to **zero** everywhere in the original Gaussian window, even allowing an adaptive encoder. Thus the order of the alphabet needed at the Gaussian window is sharp; the comparable-constant regime remains open.

An adaptive encoder here uses the current raw observation, the previous reported messages and any public independent seed to select its k-ary report. It does not retain an unreported raw history; such a private history is a different problem, since an encoder could store the entire uncompressed experiment and transmit an estimate at the end.

## Prefix erasure inequality

Let S_ad(N,k) be optimal uniform-prior success and S_full(N) its uncompressed analogue. For every integer 0≤h≤N,
    S_ad(N,k) ≤ S_full(N−h) + sqrt[(1+O(1/m)) h k/(216m⁴)].
Here the constant comes from the six signed types; one can cap k at 2m in the order bound with no effect on the critical conclusion.

For a single prescribed encoder compare candidate x's report law P_x to the spike-free reference Q. At a report bin with raw background B, write D_x for the sum of its signed increments targeting x. Uniformly |D_x|/B=O(1/m). In reverse relative entropy, expanding −log(1+D_x/B) yields
    (1/m) sum_x KL(Q || P_x)
       = (1+O(1/m))/(2mK) · sum_bins [ sum_x D_x² / B ],
where K=binom(12m,2). The linear term sums to zero for each x. The [per-symbol sign-energy bound](harmonic_collatz_phase_global_alphabet_information_law_20261210.md) gives sum_x D_x²/B ≤ (4/(3m))(1+O(1/m)): for each x use the sign of the sum, discard opposite contributions, and apply Cauchy–Schwarz to the surviving sign, whose full per-candidate sum of squared spikes divided by backgrounds is (4/(3m))(1+O(1/m)). Summing over at most k bins gives (1+O(1/m))k/(108m⁴). This average bound is uniform in the encoder.

Now run the first h steps of any adaptive protocol on reference observations. The chain rule for KL in the reverse direction averages conditional divergences under the common reference history, which does not depend on x. The conditional encoding rule is therefore a single prescribed encoder at each history, so the above bound sums to (1+O(1/m))hk/(108m⁴). Pinsker and Cauchy–Schwarz bound average total variation between the true prefix transcripts and the reference prefix by the square root in the claim. Future fresh raw observations are independent of the prefix given x, so the comparison applies to the whole run if both versions receive fresh observations from the true candidate after the prefix. In the reference version the first h reports have no parameter information. Giving all N−h remaining raw observations to the decoder can only help; it can simulate all adaptive report maps using the independent reference prefix. This proves the inequality, including for shared randomized protocols.

## The sharp alphabet order in the Gaussian window

Suppose k=o(m/sqrt(log m)) and set N=54m³[log m+t sqrt(2 log m)] for fixed t. Choose h so that
    m³ sqrt(log m) ≪ h ≪ m⁴/k,       h≤N.
Such an h exists because N/(m³ sqrt(log m))→∞. The square root error vanishes. The remaining full experiment is below its Gaussian window by an unbounded number of window widths. By monotonicity and [the Gaussian profile](harmonic_collatz_phase_swap_gaussian_sampling_window_20261210.md), its success tends to zero. This is true for the uniform prior and therefore rules out nonzero worst-case success as well. Above the alphabet scale, Gauss's sieve attains the exact uncompressed curve, and no adaptive protocol can beat uncompressed data.

The argument locates the loss in a prefix that costs many window widths but cannot yet carry marked information. It neither determines the boundary k proportional to m/sqrt(log m) nor treats deterministic Collatz trajectories.
