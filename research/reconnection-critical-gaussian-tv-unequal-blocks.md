# The reconnection threshold has an exact Gaussian window, even at unequal sizes

The [equal-block reinforcement threshold](https://github.com/eliottcassidy2000/abstract-structures/blob/b3bda56a86b9b8946417b7dc5f8a76a708516ad0/marked-matching-walk/equal-block-pairing-reinforcement-threshold.md) identifies the sqrt(q) scale for q cut components. Here is the exact TV limit on that scale, including unequal cut sizes. The two [marked reconnection laws](https://github.com/eliottcassidy2000/math/blob/ef0625f46632354da86979135c2d76a7502e107c/research/fixed-cycle-several-cuts-rising-port-law.md) use the same sizes and fixed return cycle.

Let sizes s_i, 1≤i≤q, satisfy uniform positive lower and upper bounds on s_i/√q. Put k=q−2, n=∑s_i, p_i=s_i/n, β=3n, and assume
```
bar s / √q → c>0,
eta_q = (1/q) sum_i (bar s/s_i) → eta.
```
Under H the length-k Prüfer word is iid with probabilities p_i. Under R it is Pólya with weights βp_i−1. If Φ is the standard Gaussian CDF, the TV limit between entire reconnection trees is
```
2 Φ( sqrt(eta−1/2)/(6c) ) − 1 .
```
For equal blocks this is 2Φ(1/(6√2 c))−1. At unequal sizes, losing one port per component introduces an extra term beyond the collision count.

## The optimal critical read

Write N_i for the word occupancy of the named component i and set
```
T = sum_i [binom(N_i,2)−N_i]/p_i − [binom(k,2)−qk],
V = binom(k,2)(q−1) + k(sum_i 1/p_i − q²).
```
The one-bit test `T ≥ V/(2β)` attains the full limiting TV. The linear subtraction affects the unequal case. In the equal case it is constant and the statistic reduces to Euler's collision count. Everything needed is in the degrees of the **named** reconnection tree.

## Likelihood expansion and the two variance contributions

With logarithms natural the log likelihood of R against H is exactly
```
Λ = sum_i sum_{j=0}^{N_i−1} log(1+(j−1)/(βp_i))
                      − sum_{j=0}^{k−1} log(1+(j−q)/β).
```
This follows by expanding the products of rising port weights and dividing by the iid probabilities. The linear term is T/β. Write the numerator of the quadratic correction as
```
W = sum_i [2 binom(N_i,3) − binom(N_i,2) + N_i]/p_i²
                          − [2 binom(k,3) + (1−2q)binom(k,2)+q²k].
```
Binomial occupancy moments under H give E W=V exactly. Resampling one iid label changes at most two occupancies; the change of the random part of W is bounded in L² norm by O(q²), since p_i is uniformly of order 1/q and the affected occupancy moments stay bounded (including at the resampled label). The elementary independent-coordinate variance bound Var(F)≤(1/2)∑ E[(F−F_resampled)^2] gives Var(W)=O(q^5). Hence (W−V)/β²→0 in L². The cubic error has expected size O(q^(-1/2)): for x≥−1/2 the log remainder after degree two is bounded by a constant times |x|³; the numerator sum over each label is controlled by O(1+N_i^4), uniformly integrable under H, and the denominator has k shifts of order q. Thus
```
Λ = T/β − V/(2β²) + o_P(1).
```

To see why V has those two terms, decompose T into the sum over position pairs of the centered kernel 1_{X=Y}/p_X−1, minus the sum over positions of 1/p_X−q. The kernel has conditional mean zero given either label; different unordered position pairs have zero covariance, and its variance is q−1. It is also orthogonal to all single-position terms. The linear term has variance k(sum 1/p_i−q²). In particular the asymptotic variance V/β² is σ²=(eta−1/2)/(9c²).

## Gaussian limit and full statistical distance

In the sequential formulation T is the martingale sum with increment at the next label X equal to `(N_(X,t)−1)/p_X−(t−q)`, where N_(i,t) counts the first t labels. The conditional variance is
```
sum_i (N_(i,t)−1)^2/p_i − (t−q)^2.
```
The sum of these conditional variances has expectation V and variance O(q^5) by independent-coordinate replacement: changing one past label changes each later summand in L² norm by O(q) using bounded occupancy moments, hence changes the sum in L² norm by O(q²). The increments have unconditional fourth moments O(q^4), so after normalizing by β the sum of fourth moments is O(1/q). The conditional variance therefore converges to σ² and the martingale Lindeberg condition holds. The [martingale CLT of Brown](https://www.scienceopen.com/document?vid=145073b1-950f-4de0-b766-a83b8cc8cb30) gives T/β⇒N(0,σ²).

Thus under H, Λ⇒N(−σ²/2,σ²). TV is E_H[(1−exp Λ)_+], a bounded continuous function of Λ, giving 2Φ(σ/2)−1 by Gaussian integration. The threshold on T agrees with the likelihood-ratio threshold outside an H-event of probability tending to zero because the limiting log likelihood has no atom at zero. For the same event under R, use uniform integrability of exp Λ: these nonnegative variables have mean one and their lognormal limit also has mean one, so convergence in distribution plus equality of means gives uniform integrability (truncate at continuity levels). This proves optimality of the explicit bit. No claim is made that these near-equal critical size samples are themselves frequent without conditioning on cut sizes.

Archive contrasts: [weighted first differing digit](https://github.com/eliottcassidy2000/math/commit/ccf3de6fa18dfee09db55f251481472bf1631f29) separates precision costs under one marked frame; [unmarked Gram versus ternary lift](https://github.com/eliottcassidy2000/math/commit/31626563a33f491ffa4c383217fd98d5efa28eab) keeps the information discarded by an aggregate; [the Fermat two-sheet trie](https://github.com/eliottcassidy2000/math/commit/5571e34075fb0f699ee41b48b517c9552289a7bc) gives a distinct example where full distance reduces to a chosen statistic only after a precise matching law.
