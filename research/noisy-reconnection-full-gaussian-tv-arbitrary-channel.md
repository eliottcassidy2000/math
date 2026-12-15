# Fourth-power channel information gives the full critical TV limit

The [noisy-port fourth-power law](https://github.com/eliottcassidy2000/abstract-structures/blob/257b6c2e3964a7b6315d0d8a13341dcb82be99a5/marked-matching-walk/noisy-port-fourth-power-information.md) prices the exact finite variance of observed scores. In the critical reconnection window this is also the **full asymptotic TV budget**, for arbitrary independent read channels (which may change with q). No regularity of the output probabilities is required.

Use the [critical unequal-block assumptions](https://github.com/eliottcassidy2000/math/blob/53c470a64fad861eb1fa5226153534c1c73cd1f4/research/reconnection-critical-gaussian-tv-unequal-blocks.md): k=q−2, p_i comparable to 1/q uniformly, β=3∑s_i comparable to q^(3/2), and the full hidden-score variance converges to v_full. Under H draw iid latent labels with probabilities p_i. Under R use the Pólya law of initial weights βp_i−1. Read each label independently through any channel W. Write C for its centered conditional-expectation operator, σ_j its singular values, and f(i)=1/p_i−q. If
```
v_q = [ k ||C f||² + binom(k,2) sum_j σ_j^4 ] / β²  → v,
```
then the TV distance between the **entire noisy words** tends to
```
                      2 Φ(√v/2) − 1.
```
In the equal-size calibrated case, f=0. Marked retention d therefore gives v=d² v_full, while unmarked replacement gives v=d⁴ v_full. At half retention the Gaussian shift (not just an information proxy) is twice as large with the erasure locations marked. If the displayed variance has no limit, the formula applies to each convergent subsequence.

## Replica proof

Under H let S be the normalized hidden linear-plus-pair score T/β from the source. The full likelihood L has
```
log L = S − v_full/2 + o_P(1),
S ⇒ N(0,v_full).
```
It is uniformly integrable because E L=1 and its limiting lognormal has mean one. Given the observed word Y, take two independent posterior replicas of all latent labels X^(1),X^(2), write S_1,S_2 for their scores, and S_o=E[S_1|Y]. For each q the variances of S_1 and S_2 agree with the hidden variance, and
```
Var(S_o)=Cov(S_1,S_2)=Cov(S_1,S_o)=Cov(S_2,S_o)=v_q .
```
This follows from conditional independence and the exact fourth-power formula. The three scores converge jointly to a Gaussian triple with these limiting covariances. In particular the two hidden Gaussian scores are independent conditional on the observed Gaussian score, with conditional mean S_o and conditional variance v_full−v.

**Joint CLT detail.** At position t use the independent vector V_t consisting of the observation and both posterior replicas. Each score is a sum of single-position terms and centered pair kernels. The two replica kernels are K(x,x')=1_{x=x'}/p_x−1; the observed kernel is its conditional expectation given the two observations. Given either endpoint every kernel has conditional mean zero, conditional absolute first moment at most 2, conditional second moment O(q), and absolute bound O(q), by the same bounds on K and Jensen. Every single-position term is O(q). For any fixed linear combination the sequential increments are martingale differences. Their fourth moments are O(q⁴): for each replica this is the centered binomial-occupancy bound given its fresh label, and for the observed increment it follows by conditional Jensen applied to the replica increment. To control the predictable variance, replace one past vector. The later increments change by differences Δ of at most one past pair term per kernel, with E_fresh|Δ|≤C and |Δ|≤Cq. The change in each conditional second moment has L² norm O(q): for the cross term use
```
 (E_fresh |D Δ|)^2 ≤ E_fresh|Δ| · E_fresh[D² |Δ|].
```
In the last expression, condition on the fresh vector and both versions of the replaced vector. The sum in D from the other past positions is centered with second moment O(kq), by endpoint centering and the conditional second-moment bound. The omitted term and the single-position part are O(q). Averaging thus gives E[D²|Δ|]=O(q²). The Δ² term satisfies the same L² bound directly. Independent-coordinate replacement bounds the variance of the summed predictable variance by O(q⁵), which is o(β⁴). The normalized fourth-moment sum is also o(1). The martingale CLT and Cramér–Wold prove the joint claim, including degeneracies by the second-moment bound.

**Recover the noisy likelihood, not just its derivative.** The observed likelihood is E[L|Y]. For a fixed cutoff M, approximate L in L¹ by f_M(S)=min(exp(S−v_full/2),M), with an error tending to zero when q→∞ and then M→∞, using uniform integrability and the log-likelihood expansion. Define g_M(z)=E f_M(z+Z), Z∼N(0,v_full−v) independent. The replica CLT proves
```
 E[( E[f_M(S_1)|Y] − g_M(S_o) )²] → 0 .
```
Indeed expand the square: its first term is E[f_M(S_1)f_M(S_2)], and every term has a limit by bounded continuity. Conditional independence of the limiting replicas given their common Gaussian component makes the three limits cancel. Consequently the noisy TV converges to half the expected absolute difference from one of the Gaussian conditional likelihood. Letting M increase, that likelihood is exp(G−v/2) with G∼N(0,v); the normal integral is the claimed TV. The truncation is essential: this argument does not assume that the untruncated exponential of a finite collision score has bounded second moments.

## Predetermined rotating channels

The same proof works with an arbitrary distinct, predetermined independent channel W_t at each draw. Let C_t be its centered conditional expectation and G_t=C_t^* C_t. Replace the retained variance by
```
v_q = [ sum_t ||C_t f||² + sum_{t<u} tr(G_t G_u) ] / β².
```
The finite overlap formula follows by projecting the identity kernel onto the two read spaces, as in the [rotating-pool overlap calculation](https://github.com/eliottcassidy2000/math/blob/ca30a31a34689137ba8da35c3f58964d22c02c06/research/reconnection-rotating-pools-overlap-score-and-nested-budget.md). The replica vectors remain independent, now not necessarily identically distributed, and all martingale estimates used above were uniform in the read channel. Thus the full TV has the same Gaussian limit for any limiting v. If all projected linear and pair variances vanish, the limiting TV vanishes **at this critical scale**; finite higher-order circuits can still distinguish the laws, as in [the rotating binary circuit](https://github.com/eliottcassidy2000/math/blob/a3f86c5b54e5fcc719b5e3ac84372fa840a7b65e/research/reconnection-rotating-binary-circuit-exact-tv.md). This specifies where the pair budget is complete and where it is not.

The calculation is about independent reads; adaptive or jointly correlated noise need not obey this budget. It concerns the specified critical two-sampler comparison, not actual prime-gap dynamics.

Archive contrasts: [named transition rank of the binary overlap](https://github.com/eliottcassidy2000/math/commit/4da992b5686131aa4a1d7244b0f06dda2679c167), [paired Witt determinant frames](https://github.com/eliottcassidy2000/math/commit/48032685325f0119812e67ac712f9f31404d3c3f) (use the marked rather than implicit comparison), and [exact Fermat read at fixed present value](https://github.com/eliottcassidy2000/math/commit/ccf3de6fa18dfee09db55f251481472bf1631f29) illustrate distinct ways a record of which coordinate was read changes detection.
