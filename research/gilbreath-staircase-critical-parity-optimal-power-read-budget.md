# The critical staircase clock stores its one-register evidence logarithmically

At the [oscillator threshold](https://github.com/eliottcassidy2000/math/blob/9cde825c16d4182d52337f45c53a9645fee4ea71/research/gilbreath-cauchy-oscillator-sharp-parity-detection-scale.md), take t=τ/sqrt(m log m) for fixed τ>0. [Euler's product comparison](https://github.com/eliottcassidy2000/math/blob/4e62659ce672f299751a716533da793e13233cac/research/euler-staircase-critical-parity-tv-gaussian-profile.md) gives the exact whole-register test. It can be achieved in specified fractions with a sharp **power-law read budget**.

In either one of the parity registers, allow q_m named bit reads, with no rereads and 1≤q_m≤number of available lengths. If log q_m/log m→β∈[0,1], the optimal attainable TV (under equal priors the optimal success is (1+TV)/2) is
```
fair versus t:   2Φ(τ√β/(4π))−1,
−t versus t:     2Φ(τ√β/(2π))−1.
```
Reading the q_m longest lengths of the chosen parity achieves these limits. Even adaptively selecting a named unread length cannot improve the profile. This does **not** limit arbitrary nonlinear reports or access to both registers.

## The long-end harmonic ledger

Use s=(m−i)/2 on the active sheet and s=(m−i−1)/2 on the inactive sheet, both ordered from the longest length. Write d_s for the actual positive marginal bias. The [oscillator estimates](https://github.com/eliottcassidy2000/math/blob/9cde825c16d4182d52337f45c53a9645fee4ea71/research/gilbreath-cauchy-oscillator-sharp-parity-detection-scale.md) give `d_s ≤ C_τ/sqrt((s+1)log m)` everywhere. For s≥log² m the relative estimate is `d_s=(1+o(1)) t a_i²/4`, uniformly, with the exact amplitudes given there. For log² m≤s≤m^(1−ε), any fixed ε>0, Stirling gives
```
d_s² = (1+o(1)) τ²/[16π² s log m]
```
uniformly for both sheets. Thus the total up to s<q_m tends to βτ²/(16π²); at β=1 use truncation at m^(1−ε) and the whole-register upper bound, and at β=0 use the envelope. In particular the first O(log² m) lengths by themselves contribute o(1).

This is also the largest asymptotically attainable sum of q_m squared biases. For β<1, first restrict to s≤m^(1−ε) with ε chosen so β<1−ε. The maximum contribution from later indices is O(q_m/[m^(1−ε)log m])=o(1). In the retained range discard s<log² m at cost o(1) for every subset, then use the decreasing harmonic bound on the sum of q_m retained weights. At β=1 the whole-register bound again suffices. The information is consequently spread uniformly over the logarithmic distance scale from the long end, not uniformly over physical lengths.

## Why feedback cannot help in this one-register model

Euler's TV approximation replaces the **entire** register under each hypothesis by a product of its actual marginals with o(1) loss. Applying any adaptive transcript to that register cannot enlarge the approximation error. In the independent product experiment a smaller-bias channel can be simulated from a larger-bias channel by flipping its bit independently with probability `(1−d_small/d_large)/2`. The same randomized transformation works under both hypotheses, for (fair,+t) as well as (−t,+t).

Induct on the remaining read budget. If a policy's first read is index j, then after either outcome the remaining q−1 largest biases outside j dominate any continuation by induction (unread bits remain independent conditional on either hypothesis). Thus reading j and those q−1 best others nonadaptively dominates the policy. The q globally largest biases dominate this fixed set by the coordinatewise bit flips. This proves that feedback cannot outperform the largest-bias fixed bank in the product model. The CLT for its product likelihoods has variance parameter equal to the maximal retained sum of squared biases just computed; Euler's Gaussian TV formula applies since the maximum bias tends to zero. Truncation to the longest lengths gives the same parameter, without requiring exact finite monotonicity across indices.

This is a quantitative [marked read-budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) result for the uniform geodesic at independent binomial time. For example m^(1/4+o(1)) reads achieve half the whole-register Gaussian displacement, and any smaller power cannot. It is not the uniform interval-state law or a statement about prime adjacency.
