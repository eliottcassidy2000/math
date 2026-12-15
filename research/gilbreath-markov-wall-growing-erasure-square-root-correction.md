# Square-root erasure budgets see the curvature of the killed Perron root

The [fixed-erasure hidden-Markov wall law](https://github.com/eliottcassidy2000/math/blob/b790bbdb0c2c3b3e7108bb322547ea06adfc2cb6/research/gilbreath-cap-three-hidden-markov-critical-poisson-law.md) gives an anchored probability at length k of order k^e times a persistence rate to the kth power. The same analytic objects give a uniform refinement for growing e. At **e of order √k**, a second spectral statistic enters, even for a single anchor.

Keep that note's positive finite hidden-chain hypotheses and notation: T_0 and T_1 are the two emission matrices, λ(z) is the simple eigenvalue near ρ=λ(0), and κ>0 is the anchoring prefactor. Define
```
a = λ′(0)/ρ > 0,
b = (log λ)″(0)/2.
```
For each fixed C, uniformly over integers 0≤e≤C√k, one has
```
Pr(preceded by a 1, at most e ones in the next k sites)
  = κ ρ^k (k a)^e/e! · exp[ (b/a²) e²/k ] · (1 + O_C(k^(−1/2))).
```
Thus the fixed-e leading expression remains asymptotically correct for e=o(√k). At e/√k→c the relative correction is exp(b c²/a²). This statement is for a single interval; it does not extend the Poisson, clustering, or infinite-wall assertions to a growing erasure budget.

## Proof with a coefficient majorant

The probability is [z^e] of the anchored generating function divided by 1−z. On a fixed small disk, the positive-chain spectral gap gives
```
F_k(z)/(1−z) = G(z) λ(z)^k + O((ρ−δ)^k),
G(0)=κ, G analytic.
```
For example, a common contour around the rest of the spectrum bounds the matrix-power remainder uniformly on a smaller disk. Its coefficient is exponentially negligible after division by ρ^k(ka)^e/e!: Cauchy's bound on a fixed-radius disk of radius R gives a factor (1−δ/ρ)^k e!/(kaR)^e, bounded by (1−δ/ρ)^k for sufficiently large k in the stated e range.

Write log(λ(z)/ρ)=a z+b z²+H(z), where H(z)=O(z³). To compare coefficients after multiplying by exp(kaz), use
```
 [z^e](exp(kaz) J(z)) / ((ka)^e/e!)
   = sum_{j=0}^e J_j (e)_j/(ka)^j.
```
The absolute value is bounded by the coefficient norm ∑|J_j|t^j at t=e/(ka). This norm is submultiplicative. Replace G(z)exp(kH(z)) by κ inside J=G exp(kH) exp(kb z²). The cost in this norm is
```
O((t+k t³) exp(O(k t³)) exp(k |b| t²)) = O_C(k^(−1/2)).
```
This uses ordinary analytic coefficient bounds on a fixed disk, not a pointwise error evaluated at a saddle. After replacement the normalized expression is
```
κ sum_{j≥0} (kb)^j (e)_(2j) / (j! (ka)^(2j)).
```
With x=|b|e²/(ka²), replace (e)_(2j) by e^(2j). For e≥1 their difference is at most binom(2j,2)e^(2j−1), by counting ordered draws with a collision; this also holds when 2j>e. Summing absolute errors gives O((x+x²)exp(x)/e)=O_C(e/k), and e=0 is exact at this step. The exponential sum is κ exp((b/a²)e²/k), bounded away from zero when e≤C√k. This proves the relative formula.

For iid Bernoulli marks, λ(z)=ρ+(1−ρ)z, giving b/a²=−1/2 and exactly the expected finite-binomial correction exp(−c²/2) from (k)_e/k^e. For correlated marks, the correction depends on the curvature of λ, not merely the zero-run rate ρ. As in the [all-lag finite-order indistinguishability example](https://github.com/eliottcassidy2000/math/blob/c803a3c8a60341bf524de3bdd09a230a9dbb820f/research/ramanujan_gilbreath_all_lag_kwise_independent_persistence.md), none of this supplies the corresponding arithmetic estimates for actual prime gaps.
