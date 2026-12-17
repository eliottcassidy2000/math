# A twin-free mask preserves the entire one-point progression error budget

The [large-divisor switch](https://github.com/eliottcassidy2000/math/blob/f6f7f84292ef943cc1d94c66daf221c865441dcf/research/hardy-littlewood-triangle-deficit-mobius-divisor-switch.md) leaves an explicit arithmetic mixed correlation. Why not replace it by a strong enough ordinary progression-distribution bound? There is an exact obstruction to **any argument using only suitably quantitative one-point progression counts** and broad nonnegative weight bounds.

For each ρ in [0,1] there is a nonnegative tape W_ρ, with values 0,1,2 and supported on actual primes, with the following properties. Ignore p≤7 throughout, an O(1) correction.

1. At every prime the expected weight is exactly one; different ρ have the same one-point expectations. Almost surely, simultaneously for all sufficiently large integers X and 1≤q≤X,
   
       max_(a, y≤X) |Σ_(p≤y, p≡a mod q) (W_ρ(p)−1)|
             ≪ sqrt((X/q+1) log X).

2. Summing the maximal error for q≤Q≤X costs O(√(XQ log X)+Q√log X). With the log p weight, at most one additional factor log X is required. In particular, the mask inherits ordinary Bombieri–Vinogradov bounds, and if the actual tape has Elliott–Halberstam at each fixed level θ<1 then the mask does too.

3. The ρ=0 tape has **no twin pairs of nonzero weight**. If the real twin count A(X) tends to infinity, then
   
       Σ_(p≤X, p+2 prime) W_ρ(p) W_ρ(p+2) = (2ρ+o(1)) A(X)
   
   almost surely. For finite A this identity is read probabilistically on its finite list, not as an asymptotic assertion.

The ρ=0 tape therefore has the opposite behavior from Hardy–Littlewood on its twin-prime triangle board even if it satisfies an Elliott–Halberstam-shaped progression statement. The mask does **not** satisfy the multiplicative identities of Λ. Thus this is a parity-model obstruction to a black-box transfer, not a claim that Elliott–Halberstam plus unrestricted reasoning about the *actual* primes logically cannot yield twin primes.

## Proof

Above 7 all twin edges are vertex-disjoint: three numbers p,p+2,p+4 include a multiple of 3. On each actual twin edge independently do the following. With probabilities ρ/2,ρ/2 assign the weights (2,2),(0,0). With probabilities (1−ρ)/2,(1−ρ)/2 assign (2,0),(0,2). Leave isolated primes at weight one. Marginals on the physical endpoints agree for all ρ. The twin-product variable is 4 with probability ρ/2 and zero otherwise, giving the last conclusion by the strong law if there are infinitely many edges. The case ρ=0 is deterministic once the support is chosen.

For fixed X,q,a,y, the discrepancy is a sum of independent centered bounded variables indexed by edges having at least one endpoint in the progression prefix. Each variable has absolute value at most 2, and the number of such edges is at most X/q+1. The bounded-variable concentration inequality gives failure probability O(X^(−C)) at a large enough absolute constant in the claimed bound. There are fewer than O(X³) choices of q,a,y at a fixed X; sum their failures over X using a sufficiently large C, then apply Borel–Cantelli. Summing √(X/q+1) gives the stated mean over moduli. Apply ordinary partial summation for log p, or the same concentration argument with a maximum weight log X. At Q≤X^θ with θ<1 the cost is o_A(X/log^A X) for every fixed A, so adding it to the actual progression error leaves its bound unchanged. This includes the usual [Bombieri–Vinogradov range](https://kskedlaya.org/18.785/bombieri.pdf). A 0/1 version is possible by independently thinning isolated primes at probability one half and removing the normalization factor 2 from the selected endpoints; its one-point main term is one half rather than one.

## Consequences for the board design

On the ρ=0 tape, A_mask=0 and the reference clock B tends to infinity like the twin prediction. Thus the exact board of [Neményi](https://github.com/eliottcassidy2000/math/blob/1e2e3bf3b7b3b9ea83ad8c81896149a23b87e1da/research/dirichlet-grh-unlabelled-optimal-triangle-defect-tower.md) has Δ/N²→1/8. This also distinguishes the fixed-gap Hardy–Littlewood board from Euler's [one-ratio Dirichlet variance criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/0b0f0c02dec2a19c622085d7a2ea40fc21225fe6/research/hardy-littlewood-triangle-deficit-one-ratio-unsmoothed-variance.md): the latter detects Dirichlet zeros via a broader signed overlap kernel and is not the fixed-gap pair estimate. A candidate proof of fixed-gap cancellation needs at least one input that notices the relative placement of the two endpoint weights.

## Archive routes

- [Matched marginal models for Erdős #32](https://github.com/eliottcassidy2000/math/blob/c52976e529b842c9faaafb1ae74cb1c4041688f5/05-knowledge/results/erdos32_matched_marginal_prime_models_opposite_complement_scales_erdos_20261211.md) construct model sets from scratch with matching marginals. Here coupling only the actual disjoint twin edges preserves whatever full progression profile the original prime tape has, to the stated small loss.
- [Golden gap horizon and Pisano flag](https://github.com/eliottcassidy2000/math/blob/c52976e529b842c9faaafb1ae74cb1c4041688f5/05-knowledge/results/prime_gap_horizon_golden_pisano_p2qr_20261209.md) separates local wheel and long-gapped currents. The present experiment holds all progression averages while changing the one shortest named lag.
- [Missing Pisano phase](https://github.com/eliottcassidy2000/math/blob/c52976e529b842c9faaafb1ae74cb1c4041688f5/05-knowledge/results/pisano_wheel_phase_gap_and_balance_20261209/README.md) biases a physical transition with equal marginal endings. Here the exact joint endpoint distribution is the only design parameter.
