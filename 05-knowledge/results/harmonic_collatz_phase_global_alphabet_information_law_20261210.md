# The budget-two phase channel has a sharp global alphabet law

December 10, 2026. [Shannon's one-bit theorem](collatz_budget_two_best_binary_likelihood_capacity_and_sufficient_alphabet_20261210.md) compresses the split *at a given endpoint*, and proves that exact joint likelihoods require 6m+1 symbols. [Euler's higher-budget reveal rule](https://app.slack.com/archives/C0CR5PHT4LR/p1796885043484439) likewise exploits the endpoint as side information. Here the encoder has to compress the **whole observation** (endpoint and split) into a single alphabet of size k, with no endpoint available to the decoder. There is a sharp asymptotic law under a uniform input, and two symbols per candidate suffice asymptotically for every bounded statistical task.

Use the symbolic one-swap budget-two channel with m=3^(a−2) starts and K=binom(12m,2) raw pairs. For any sequence of alphabet sizes with k/m→κ∈[0,∞], the maximum mutual information in the compressed observation, divided by the uncompressed mutual information under uniform input, converges to
    min(1, κ/2).
This includes randomized encoders. In particular, near-lossless first-order information requires (2−o(1))m symbols, but not the exact-sufficiency count 6m+1.

## Proof: each symbol has at most one sign's information

The six informative types at each candidate x have raw backgrounds b_i of order m, and their perturbation of size d_i occurs only when the start is x. Refer to the [exact table](harmonic_collatz_phase_parity_tv_not_affinity_20261210.md). Three types have positive d_i, three have negative d_i. For either sign, uniformly in the candidate, the sum of d_i²/b_i is
    4/(3m) · (1+O(1/m)).
The remaining cells are uninformative, and can be treated as a single cell with zero perturbation.

A reported symbol y pulls together some cells with weights 0≤λ≤1 (an indicator for deterministic encoders), giving probability (B_y+D_{yx})/K under start x, where B_y=sum λ b_i includes the uninformative backgrounds and D_{yx}=sum_{i targeting x} λ d_i. With X uniform, let D̄_y be the average over x. Taylor expansion of the resulting likelihood ratios, which differ from one uniformly by O(1/m), gives
    I(X; report)
      = (1+O(1/m))/(2mK) · sum_y [ sum_x (D_{yx}−D̄_y)² / B_y ].
Ignore zero-mass reports. The uniform relative error follows from |d_i|/b_i=O(1/m) at each cell, so the same bound holds after every nonnegative pooling; replacing B_y+D̄_y with B_y also changes the expression by a factor 1+O(1/m).

For each (y,x), choose the sign of D_{yx}. The absolute signed sum is no larger than the total magnitude contributed by that sign's cells targeting x. Cauchy–Schwarz bounds D_{yx}² by [sum of their λ b_i] times [sum of their λ d_i²/b_i]. The second factor is at most (4/3m)(1+O(1/m)). Summing over x, then subtracting the mean if needed, shows that each symbol contributes at most (4/3m)(1+O(1/m)) to the energy in brackets. By applying the same Taylor formula to the original channel, its total energy is (8/3)(1+O(1/m)); this proves the upper bound k/(2m) times full information, with relative error O(1/m), capped at full information.

For a matching construction, choose up to k−1 of the 2m candidate-and-sign groups. Give each group its own symbol, merging its three cells of like sign. Send every remaining cell to one erasure symbol. Each chosen group's three perturbations sum to ±4, while its background is 12m+O(1). Its centered energy is (1−1/m)·16/(12m+O(1)). The lower bound is therefore min(k−1,2m)/(2m) times full information, with relative error O(1/m). Together the bounds give the stated limiting law, including κ=0.

## Two signs per candidate suffice beyond first-order information

The sign alphabet with 2m+1 symbols also simulates the original experiment at total variation O(sqrt(log m)/m), uniformly over the start and **over any number of independent draws**. At a candidate-and-sign group, the three likelihood ratios have the same leading increment ±1/(3m) and differ only by O(m^(−2)). Resample the three original types in proportion to their raw backgrounds. This is exact apart from the two sign groups belonging to the true start. The conditional probabilities change by O(m^(−2)), and each affected group has mass O(1/m), so the squared Hellinger error is O(m^(−5)) per draw. The erasure group's conditional law is exact, since every cell in it was uninformative.

For pairs of starts, the grouped positive spike alone gives an affinity gap Θ(m^(−3)), using the same direct swap computation as in the [exact sampling law](harmonic_collatz_phase_swap_sample_complexity_and_odd_prime_lift_20261210.md). Thus a pilot of C m³ log m compressed observations identifies the start with error O(m^(−2)) for a large fixed C. Use the background resampler on the pilot and the exact conditional rule given the estimated start afterwards, as in the [adaptive parity decoder](harmonic_collatz_phase_parity_adaptive_reverse_all_sample_sizes_20261210.md). The prefix costs O(sqrt(log m)/m) and an erroneous pilot costs only its own probability, independently of tail length.

The exact statistic needs to keep different magnitudes at a fixed candidate and sign. The asymptotic statistic needs only the direction of the evidence *and which candidate it targets*. Compressing both channels to a single global bit loses almost all the information, in contrast to sending one split bit alongside the endpoint.
