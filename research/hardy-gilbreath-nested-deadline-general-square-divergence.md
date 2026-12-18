# Any vanishing split bias with divergent square sum attains the nested optimum

The [mean-centered proof](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-gilbreath-nested-deadline-split-decay-phase-diagram.md) covered power laws down to a>1/6. Conditioning in the opposite order removes that lower endpoint altogether. Split a longest gap at depth j in proportions 1/2±ε_j. If ε_j→0, |ε_j|<1/2, and Σ ε_j²=∞, the capacity-deficit ratio converges to the [sharp universal constant](https://github.com/eliottcassidy2000/math/blob/467d0590436db6c892ab01cc61e71750af3b9940/research/gilbreath-nested-deadlines-sharp-universal-competitive-ratio.md) 3/[8(log 2)^3]. No monotonicity of the biases is needed. This includes every power decay 0<a≤1/2 and arbitrary interruptions by true midpoint cuts, provided the square sum still diverges.

## Condition on the late path, not the early phase

Let H=log 2. As in the [square-root attainment proof](https://github.com/eliottcassidy2000/math/blob/aa2d20f3816996aacb6e8563647f615115e22df7/research/hardy-gilbreath-nested-deadlines-attain-sharp-ratio.md), along a size-biased path the log-length increments X_j are independent, taking −log(1/2±ε_j) with their corresponding probabilities. All X_j lie between some fixed constants 0<a<b<∞ because ε_j→0 and every split is nondegenerate. Set S_j=sum_(i≤j) X_i, τ(t)=min{j:S_j≥t}, and U_t=S_τ−t. For each nonzero circle harmonic ω=2πr/H, the characteristic product of S_m has modulus tending to zero as m→∞: each sufficiently late factor has squared modulus at most 1−c_r ε_j².

Choose a deterministic m=m(t)→∞ so slowly that m=o(t) and
```
m · sup_(j≥t/(2b)) |X_j−H| → 0
```
uniformly over both possible steps. This is possible since their uniform tail deviation tends to zero; for instance take the smaller of sqrt(t) and the inverse square root of that tail deviation, rounded down. Now **condition on all increments after m**. Use the frozen suffix to define a reference crossing τ₀ with the early sum replaced by mH. Varying the first m increments only changes the early sum by O(m). Since each late increment is at least a, the actual crossing τ differs from τ₀ by O(m), uniformly over the conditioned suffix and all early histories. Both crossings are at depth at least t/(2b) for large t (the replacement early sum is O(m)). It follows uniformly that
```
U_t = S_m + [sum_(m<j≤τ₀) X_j − t] + H(τ−τ₀) + o(1).
```
The bracket depends only on the conditioned suffix, and the integer multiple of H disappears at circle frequencies. Taking conditional expectations therefore bounds the modulus of each nonzero harmonic of U_t by the corresponding modulus for S_m plus o(1). It tends to zero even if τ itself is widely spread across possible suffixes. This skips any concentration estimate for the total crossing depth.

Also 0≤U_t≤H+o(1) uniformly, by the same deterministic lower bound on crossing depth and the late-step estimate. Thus the uniform circular limit is the uniform interval law on [0,H]. The [threshold moment calculation and tie argument](https://github.com/eliottcassidy2000/math/blob/aa2d20f3816996aacb6e8563647f615115e22df7/research/hardy-gilbreath-nested-deadlines-attain-sharp-ratio.md#all-insertion-counts-including-ties) now give the claimed all-budget optimum. They also give every fixed real power r>1 the limiting normalized moment (1−2^(1−r))/[(r−1)(log 2)^r], without asserting that this is universally optimal for every r in (1,2).

If the square sum is finite, the [independent phase obstruction](https://github.com/eliottcassidy2000/math/blob/e31d7079533c55a5806a29f949ebc2c8e4cb6d10/research/riemann-gilbreath-nested-deadlines-square-summable-bias-obstruction.md) retains nonzero harmonics, and the oscillation theorem there addresses the cost itself. The new result supplies the whole divergent side. This concerns the synthetic nested deadline model, not the distribution of prime gaps.
