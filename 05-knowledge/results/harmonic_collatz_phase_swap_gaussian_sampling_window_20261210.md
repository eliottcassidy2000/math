# The Collatz phase-swap recovery threshold has a Gaussian critical window

December 10, 2026. [Euler's sharp threshold](https://app.slack.com/archives/C0CR5PHT4LR/p1796884923489579) finds the crossover at 54 m³ log m draws for the pure red, two-exception channel. Its transition window has width of order m³ sqrt(log m) and an explicit Gaussian profile. The same profile holds when sampling all budget-two pairs and retaining either the complete split or just its parity, despite parity's exact loss of likelihood information. This strengthens the separation between the [finite-sample likelihood comparison](harmonic_collatz_phase_parity_tv_not_affinity_20261210.md) and the [one-shot Bayes decision result](collatz_parity_READOUT_bayes_gain_not_mutual_information_20261210.md).

Write m=3^(a−2), use a uniform unknown start among the m classes, and let Φ be the standard normal distribution function. For any fixed real t, take the integer sample size nearest
    N = 54 m³ (log m + t sqrt(2 log m)).
The optimal recovery probability tends to Φ(t) in each of these three experiments:
1. sample conditioned on a pure red pair and retain the endpoint;
2. sample an arbitrary pair and retain the endpoint and its three-valued red count;
3. sample an arbitrary pair and retain the endpoint and the parity of its red count.

Keeping only the positive-exception residue class in experiment 1 replaces the factor 54 by 108, with the same profile. These are independent draws from the symbolic residue channel.

## Common likelihood form and variance

[The two-exception calculation](harmonic_collatz_phase_swap_sample_complexity_and_odd_prime_lift_20261210.md) gives disjoint sets of marked cells for the m candidate starts. Under Poissonization of N draws, the score of each candidate is a linear combination of independent cell counts. All null scores have the same law and are independent of each other and of the planted score. To see this uniformly for these experiments, a type i has raw background b_i and increment d_i (possibly negative) only at the planted candidate's cell. With K the total number of possible pairs, its null mean is λ_i=N b_i/K and its score weight is
    w_i=log(1+d_i/b_i).
The candidate score is sum_i w_i X_i. The Poisson log-likelihood constant is independent of the candidate, so maximizing this score is optimal. Any remaining cells have start-independent laws. This includes the collapsed other-class symbol when retaining just the positive exception.

For pure red, K=binom(6m,2), and backgrounds 3m−3,3m+1 carry increments +1,−1. For the full split, K=binom(12m,2). There are two pure splits with two backgrounds each of size 3m+O(1) and increments of magnitude 1; the mixed split has two backgrounds 6m+O(1) with increments of magnitude 2. For parity, even merges the pure splits with aligned increments, so both parity types have two backgrounds 6m+O(1) carrying increments of magnitude 2. In all three cases the centered null variance is
    v=sum_i λ_i w_i² = [N/(27m³)](1+O(1/m)).
With only the positive class in experiment 1, the divisor is 54m³ instead. The planted mean exceeds the null mean by v(1+O(1/m)), because w_i=(d_i/b_i)(1+O(1/m)); the planted variance is also v(1+O(1/m)). The planted score centered at its own mean and divided by sqrt(v) tends to a standard normal: the weights are O(1/m), and the cubic cumulant remainder is O(v/m).

## The null maximum at the required resolution

Put l=log m and suppose v=2l+O(sqrt(l)). For a null score S centered at its mean its cumulant function on bounded real parameter u is
    log E exp(uS) = vu²/2+O(v/m),
with the same error bound for its first two derivatives. Consequently the maximum of the m−1 null scores is
    sqrt(2vl) + o_P(sqrt(v)).
For the upper bound, use the exponential inequality at x=sqrt(2vl)+ε sqrt(v), with u=x/v. The tail bound has exponent −x²/(2v)+O(v/m)=−l−ε sqrt(2l)+O(1); multiplying by m goes to zero.

For the lower bound take x=sqrt(2vl)−ε sqrt(v) and tilt the score at u=x/v. The tilted mean is x+O(v/m), the tilted variance is v(1+O(1/m)), and the tilted centered score is asymptotically normal after scaling by sqrt(v), again by the cubic cumulant bound. Thus the tilted probability of [x,x+δ sqrt(v)] stays bounded away from zero for any fixed δ>0. Converting back, the original tail is at least a fixed constant times
    exp(−x²/(2v)−u δ sqrt(v)+O(v/m)).
Take δ<ε/2. Then m times that lower bound tends to infinity; independence forces the maximum to exceed x with probability tending to one. This establishes the needed resolution without any approximation to the finer extreme-value fluctuations.

At the stated N we have v=2l+2t sqrt(2l)+o(1). The difference between the planted mean (relative to the null mean) and the null maximum, divided by sqrt(v), tends in probability to t, since
    (v−sqrt(2vl))/sqrt(v)=sqrt(v)−sqrt(2l).
The planted normal limit proves Φ(t), regardless of ties (the limiting normal comparison has no atom). To remove Poissonization, vary the Poisson mean by ±η m³ sqrt(log m). Its standard deviation is negligible relative to this change; the prior and optimal success are unchanged by observing the independent total and success is monotone in sample size. Squeeze fixed-N success and then send η to zero. All three channels have the same critical window although the parity read is not exactly sufficient.
