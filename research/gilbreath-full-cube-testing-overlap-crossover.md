# The full flip cube has an exact testing-overlap crossover

[Euler's Hellinger crossover](https://github.com/eliottcassidy2000/math/blob/b589a5b6d99f769320ad4d6b4432219cf18f286e/research/euler-gilbreath-full-flip-hellinger-crossover.md) and [the separated testing bound](https://github.com/eliottcassidy2000/math/blob/bff447a87481a6ff1ffce147e59ecc9f10cff51b/research/gilbreath-strong-signal-growing-omissions-overlap.md) concern different functionals. On the full chart the testing overlap itself has the same crossover center, but a different constant due to the entropy correction in the tilt.

Let j=Q, K=2^Q, c=Q log 2, and use the full flip Gaussian experiment, retaining its independent paired coordinate. Set a=√(2λ/Q), x=a²/8. Let S be the sum of the weighted single-component testing overlaps. If Q→∞, x→∞, and Q e^(−x)/a→τ∈[0,∞), then
```
(1−T_Q)/S → exp(−2^(−1/3) K_H τ),
```
where K_H is Euler's positive one-lane affinity constant,
```
K_H=(1/(2√(2π))) ∫[ exp(u/2)+exp(−u/2)−√(exp(u)+exp(−u)) ] du.
```
The finite positive τ window is x=log Q−(1/2)log log Q+O(1). The 2^(−1/3) factor genuinely distinguishes the testing and half-tilted affinity ratios. No assertion is made here for τ→∞ or for primes.

## The testing tilt and its lane defect

Write L for the full-cube likelihood and F for one component including its weight 2^(−Q). Choose the saddle for the weighted component:
```
p=1/2 + c/(3λ)=1/2+(log 2)/(12x).
```
Under the F^p tilt, log F is exactly centered Gaussian of variance 3λ. For any positive likelihood H, define g_p(u)=exp(−p u) for u≥0 and exp((1−p)u) for u<0. Then E min(1,H)=E H^p times E_p g_p(log H). Thus S=K E F^p times the centered Gaussian expectation of g_p. The ratio of tilt masses E L^p/(K E F^p) factors into Q identical lane ratios.

In the comparison lane use Y~N(pa,1). Its absolute-value density on y≥0 is 2φ(pa)exp(−y²/2)cosh(pa y). The true absolute-value density under the L^p tilt is obtained by rejection and normalization with factor
```
R_p(a y)=(1+exp(−2a y))^p/(1+exp(−2pa y))≤1.
```
This follows by comparing cosh(ay)^p with the sum of the two p-powered components; the inequality is scalar concavity. The one-lane rejected mass is
```
κ = (2φ(pa)/a)∫_(0)^∞ exp(−u²/(2a²)) cosh(pu)(1−R_p(u)) du.
```
For p near 1/2 the integrand with the Gaussian factor omitted is uniformly O(exp(−p u)): use 1−R_p(u) ≤ exp(−2pu). Dominated convergence gives κ∼K_H exp(−p²a²/2)/a, since at p=1/2 this integral equals the affinity constant above after even reflection. And p²a²/2=x+(log 2)/3+o(1). Thus the tilt-mass ratio (1−κ)^Q has the claimed limit.

## The local threshold density is unchanged

Use a coupling for each of the Q lanes: draw Y~N(pa,1), keep |Y| with acceptance probability R_p(a|Y|), and on rejection replace it with an independent draw from the normalized accepted absolute-value law. The true tilted absolute sign is denoted V. Couple the paired coordinate identically; its tilted log contribution has independent Gaussian noise of variance λ. Under the comparison component, the lane log contribution is aY−a²/2−log 2. Under the true tilt it is log cosh(aV)−a²/2.

The expected sum of the absolute differences of the lane log contributions is O(1+a²) as Q e^(−x)/a stays bounded. Here are the separate estimates. First, E[a(|Y|−Y)] is O(φ(pa)/a), by integrating the Gaussian on the negative half-line after scaling by a. Second, E log(1+exp(−2a|Y|)) is O(φ(pa)/a), from the same change of variable and the bound by exp(−2a|Y|). Third, the acceptance rejections have probability κ=O(φ(pa)/a). Their expected discarded a|Y| per lane, *including the rejection probability*, is O(φ(pa)/a) by the integral above with an extra u. The replacement aV has mean O(1+a²) because the accepted density is bounded by the comparison absolute-value density divided by 1−κ. The log cosh change is at most a times the change of absolute value. Summing these four contributions proves the bound. Since a²=8x and λ=4Qx, the lane-sum difference is o_P(√λ) at finite positive τ. More generally at τ=0, the sharper bound O(Q φ(pa)(1+a²)/a) gives o(√λ): if x≤Q^(1/2) use Q φ(pa)/a=o(1), and if x>Q^(1/2) use the exponential in x directly.

For a real lane offset m, average g_p over the common Gaussian noise of variance λ. The resulting function of m, multiplied by √λ, is uniformly bounded and uniformly Lipschitz in m/√λ: integrate g_p against the standard normal density, whose derivative is bounded, and use ∫g_p=1/p+1/(1−p), bounded here. The coupling therefore changes E_p g_p(log likelihood) by o(1/√λ). The comparison expectation itself is asymptotic to [1/p+1/(1−p)]/√(6πλ) by direct Gaussian integration. Thus their ratio tends to one, and the ratio of testing overlaps is the ratio of tilt masses proved above.

The [marked endpoint projection](https://github.com/eliottcassidy2000/math/blob/1c366c7335076c857f2711211d841b1228c3665c/research/gilbreath-intermediate-dyadic-parity-bank-chi-square.md) is what keeps the shared Gaussian coordinate available. [Conditional broadcast pooling](https://github.com/eliottcassidy2000/math/blob/cf8e224c77d8822652688577e43978f81278b008/research/broadcast-three-read-nontree-sharp-parity-switch.md) similarly requires matching the conditioning branch before comparing likelihoods. And the [gluing-cost atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinguishes equal vanishing loci from equal comparison costs: the affinity and testing ratios agree on the transition location but not its prefactor.
