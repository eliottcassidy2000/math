# Exact worst-case fixed cleanup after an alternating guard

Combine the [adaptive residual packing bound](https://github.com/eliottcassidy2000/math/blob/949e4cc7db1f196909a10c25f7b51ce012eee9b1/research/gilbreath-ordered-prime-label-guards-many-bands-fault-laws.md) with [Neményi's adjacent-gap law](https://github.com/eliottcassidy2000/math/blob/a372e800400ab292bc2c285276981205c875ced7/research/nemenyi_gilbreath_alternating_guard_exact_fixed_cleanup.md). Let the original chart have n alternating bands, original lie allowance e, and future marked erasure allowance s. At the supplied terminal transcript all surviving bands already have the same verdict. Set m=min(ceil(n/2), e+1). The sharp worst-case number of *additional fixed named threshold reads*, with repeats, is:
- m=1: zero.
- m=2: e+s.
- m≥3, s=0: max(e,2e−2).
- m≥3, s≥1: 2e+(m−1)(s−1).

For k≥2 survivors with residual lies r₁,…,rₖ the exact batch cost is 2Σrᵢ−r₁−rₖ+(k−1)(s+1): the disjoint gap between adjacent survivors i and i+1 needs exactly rᵢ+rᵢ₊₁+s+1 reads. These gaps also separate every farther pair. By Σ(rᵢ+1)≤e+1, k≤m. For k=2 the cost is at most e+s. For k≥3 the maximum is at most 2e+(k−1)(s−1). Take k=3 when s=0 and k=m when s≥1.

**Realizing tight residual vectors.** Choose k consecutive occurrences of the majority verdict, with one opposite band between each pair. Take any nonnegative profile with Σ rᵢ=e+1−k. At gap i emit rᵢ+1 leftward replies to the cut just after survivor i, and rᵢ₊₁+1 rightward replies to the cut just before survivor i+1. At survivor i the violated upper reports count Σ_{j<i}(rⱼ+1), and violated lower reports count Σ_{j>i}(rⱼ+1), totaling e−rᵢ. Each intervening band pays e+1. Eliminate any bands outside the chosen block by e+1 identical replies on each of its available outer cuts, facing in. Thus precisely the specified bands survive and the guard is terminal. One interior survivor can carry all residual budget, attaining the k≥3 bound. The two-survivor bound is attained by every tight profile.

This gives an exact worst-case conditional finish, not the optimum two-batch tree from scratch. For the five-band fixture it recovers the 2e−2 example at e≥3 without erasures and resolves all future erasure budgets.

## Fixed pooled cleanup in the same conditional model

[Parmenides's weighted cycle law](https://github.com/eliottcassidy2000/each-problem/blob/ee040347f201718d2a24e3ba120bcac2cb5a69a2/gilbreath/pooled-fixed-cleanup-weighted-cycle-law.md) gives exact cost Σ rᵢ+ceil(k(s+1)/2) for k≥2 survivors. Combining it with the same realizable packing frontier yields worst case zero for m=1, and for m≥2: e when s=0, e+1 when s=1, and e+1+ceil(m(s−1)/2) when s≥2. Indeed at fixed k the sharp price is e+1+ceil(k(s−1)/2). This uses the source's paired-report menu with sufficient addresses, not the no-reuse physical-label version. In particular pooling matches the worst adaptive named cleanup bound at s=0 in just one fixed batch.
