# Detecting the full staircase clock at 1/m requires linearly many fixed named reads

At log-odds λ/m the [full two-sheet experiment](https://github.com/eliottcassidy2000/math/blob/28ec30d1e6472a64ada1f22715e4502db52c24b1/research/euler-staircase-local-clock-tilt-smooth-field.md) has a nontrivial rank test while [either parity alone](https://github.com/eliottcassidy2000/math/blob/9cde825c16d4182d52337f45c53a9645fee4ea71/research/gilbreath-cauchy-oscillator-sharp-parity-detection-scale.md) is blind. Even mixing the two parities, no fixed bank of o(m) named lengths can detect this bias. Conversely any fixed positive fraction of the board suffices as a budget: choose a consecutive interior interval of that many lengths and read a nonnegative smooth function supported inside it.

For any fixed set I of q lengths and λ_1,λ_2 in a bounded real interval, the joint laws restricted to I satisfy
```
TV(Q_(λ1/m)|I, Q_(λ2/m)|I)
 ≤ C sqrt(|λ_1−λ_2|) (q/m)^(1/4).
```
The constant depends only on the bounded parameter interval. This bound is uniform over the physical positions of the reads, including the long edge. It is an order threshold for a nonvanishing test, not an optimal TV constant at positive sampling density. It concerns fixed banks or banks randomized independently of the path, not adaptive named probes.

## Pay only for the integrated rank-one response on the named bank

From the [oscillator equation](https://github.com/eliottcassidy2000/math/blob/9cde825c16d4182d52337f45c53a9645fee4ea71/research/gilbreath-cauchy-oscillator-sharp-parity-detection-scale.md), on |t|≤Λ/m the oscillator energy bounds w_i(t)^2 by C_Λ a_i². The initial amplitude a_i² is w_i(0)^2 on the active parity and w_i'(0)^2/Ω_i(0)^2 on the inactive parity. From the exact [active](https://github.com/eliottcassidy2000/math/blob/53d3c2e93bca15bee3f5e5aae5a6ad0a01ce1d96/research/gilbreath-cauchy-fair-clock-exact-profile-and-information.md) and [inactive](https://github.com/eliottcassidy2000/math/blob/f7729f1c2a7eeb440a46ddccdc441b4d066e38f5/research/gilbreath-cauchy-inactive-cubic-profile-and-information-growth.md) central-binomial formulas, both are bounded by `C sqrt(m/(1+m−i))`. Therefore uniformly in t,
```
sum_(i in I) w_i(t)² ≤ C_Λ sqrt(m q).
```
Indeed the largest q values of the decreasing envelope add to at most a constant times sqrt(mq). By the rank-one derivative, the difference of restricted kernels is semidefinite when the parameters are ordered. Its trace norm equals the absolute difference of its traces and is at most C|λ_1−λ_2| sqrt(q/m) by integration. The [dimension-free projected DPP comparison](https://github.com/eliottcassidy2000/math/blob/c1cdb70a8b81cabc0b00c335b57b3b12399ffe02/research/gilbreath-staircase-strong-mesoscopic-sine-transfer.md) bounds TV by the square root of twice that trace norm, giving the claimed result. This bound sees both sheets and does not assume they factor.

To attain a nonzero test with any fixed linear budget q≥ρm (ρ>0), choose a nonnegative nonzero smooth f supported in an interior interval of length less than ρ. Read its statistic on that interval. By the local tilt theorem its mean changes by `(λ_1−λ_2)J_f/(2π)`, with J_f>0 and with common finite nonzero variance. A threshold between these means gives positive limiting TV for any two distinct limiting biases. This uses both parity sheets in the interval, and does not contradict vanishing information on either sheet alone. It is the [named read-budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinction at the finer full-clock scale, not a consecutive-prime statement.
