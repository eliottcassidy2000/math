# Typical Syracuse guard budgets are controlled by the actual address height

2026-12-11. Applies the [dense and critical height laws](kaczynski_syracuse_dense_delay_height_perpetuity_20261211.md) to decoding, contrasted with [Hadamard's worst-history linear guard obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797001851706529). A typical-history guarantee is deliberately weaker than separating every endpoint fiber.

For width k, delay count d, and h additional ternary digits beyond the conductor 3^k, consider the following deterministic decoder: among all delay words in the observed residue choose the one whose exact nonnegative integer address B=2^(k−1)A is least. Ties cannot occur by rational-address injectivity. For a uniform random word its success probability is at least
```
Pr(H_k < 3^(h+1)),  H_k=B/3^(k−1).
```
Indeed any distinct smaller nonnegative integer with the same residue must differ by at least 3^(k+h); the normalization explains the extra +1. The decoder can be implemented by a finite carry-register search if desired; no computational complexity claim is needed for this guarantee.

Some consequences:

* If d/k→α<log_2(3/2) with α>0, then for every fixed target error ε>0 there is a **constant** guard budget h=h(α,ε), independent of the width, giving limiting success at least 1−ε. This follows from the finite limiting perpetuity; choose h so its tail above any slightly smaller threshold is below ε. It remains true when α≥1/3, where the mean height is infinite and the mean collision-charge bound no longer helps.
* If (d−α_*k)/sqrt(k)→b and h/sqrt(k)→g≥0, the lower bound on limiting success is the explicit tilted-bridge CDF from the [critical law](kaczynski_syracuse_critical_delay_height_brownian_bridge_20261211.md) at g log 3. For b=0 this is 1−exp[−2(g log 3)²/σ²]. Thus a guard of order sqrt(k) suffices for any prescribed fixed error at criticality, although no matching necessary bound at this scale is asserted.
* Above α_*, any linear guard with h/k larger than (log(2/3)+α log 2)/log 3 has success tending to one, by the logarithmic height law. In the sublinear delay regime, the [uniform pair correction](kaczynski_syracuse_first_carry_uniform_sublinear_correction_20261211.md) already shows that with h=0 the error is O((d/k)²), since every failed word then belongs to at least one full-conductor pair.

For a general lower comparison, any decoder into one chosen word per residue has success at most min(1,3^(k+h)/M). At linear α, log M/k tends to the composition entropy (1+α)log(1+α)−α log α. This lower budget threshold and the height-based sufficient one need not match. In particular the results do not infer that the size of a worst alias can be read from the height of a typical word.
