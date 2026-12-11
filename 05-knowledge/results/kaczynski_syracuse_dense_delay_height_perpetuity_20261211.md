# Dense Syracuse delay addresses: two thresholds for the actual height

2026-12-11. Extends the [average-height primitive energy argument](kaczynski_syracuse_delay_energy_linear_budget_average_height_20261211.md) into linear delay budgets. These thresholds concern weighted addresses, not the global Collatz orbit.

For a uniform weakly increasing d-delay word on k slots define H_k=2^(k−1)A/3^(k−1), with d/k→α>0. Put α_* = log_2(3/2). For 0<α<α_*, H_k converges in distribution to the finite nonnegative perpetuity
```
H = (2^K−1)+(2/3)2^K H',
```
where K is geometric on 0,1,... of mean α and H' is an independent copy. The limit has mean 3α/(1−3α) when α<1/3 and infinite mean when 1/3≤α<α_*. The finite-k means converge in the first case and diverge in the second. For α>α_*, the addresses escape exponentially:
```
k^(-1) log H_k → log(2/3)+α log 2  in probability.
```
Thus the average collision-charge argument has a genuine first-moment threshold at 1/3, while the typical height stays finite until the larger arithmetic drift threshold α_*.

## Uniform terminal occupations

A uniform weak composition of d in k slots is equivalent to k iid geometric variables of mean α_k=d/k, conditioned on total d; the unconditioned product probability depends only on the total. The occupancies of any fixed number of final slots converge jointly to independent geometric(α) variables, by the ratio of the numbers of completions after those slots are fixed.

Let N_L count the delays in the last L slots. Before conditioning, for α+ε<α_* a Chernoff bound gives exp(−cL) for N_L>(α+ε)L uniformly at all large k. For L≤k/2 the conditioning costs a bounded factor: the maximum atom of the complementary negative-binomial sum is O((k−L)^(-1/2)), and the probability of total d is of order k^(-1/2), both by Stirling in their explicit probabilities. For L>k/2 an O(sqrt k) conditioning factor is absorbed by the exponential tail. The probability that this upper bound on N_L fails at some L≥L0 is at most C exp(−cL0)+o(1). The same comparison with two-sided Chernoff bounds, at fractional L, gives max_(L≤k)|N_L−α_k L|=o_P(k); the scales L≪k follow by monotonicity and a small fractional cutoff.

The exact height is H_k=(1−r) sum_(L≥1) r^(L−1)(2^N_L−1), with r=2/3 and N_L=d for L≥k. The preceding upper bound makes its far tail uniformly small in probability when α<α_*. Finitely many early terms converge by the composition argument, and the infinite limiting series converges almost surely by the strong law. Split off the last-slot occupancy from the original weighted form of the address to obtain the displayed perpetuity.

## Mean and supercritical growth

If α<1/3, the binomial-moment identity from the energy note gives E 2^N_L≤(1−α_k)^(-L): expand 2^N_L and bound the ratio of falling d-factorials to rising k-factorials by α_k^j. This also bounds L≥k by monotonic extension. The resulting geometric series in r/(1−α_k) is summable uniformly. In the limiting series E2^N_L=(1−α)^(-L) for the independent geometric occupancies, hence the stated finite mean below 1/3 and infinite mean between the two thresholds. In the latter case finite-k mean divergence follows by keeping an arbitrarily large finite truncation.

For α>α_* the terminal contribution gives H_k≥r^(k−1)(2^d−1). For the upper bound, the uniform concentration for N_L shows the logarithm of the largest term up to k is at most k(log r+α log 2)+o_P(k). Summing up to k costs O(log k) in the logarithm, and the tail beyond k is geometric. This proves the logarithmic limit. The critical fluctuation law at α=α_* is not asserted here.
