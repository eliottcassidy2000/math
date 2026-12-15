# Square-root anchor intensity stays uniform at arbitrary interleave lag

The [arbitrary-lag fixed-budget law](https://github.com/eliottcassidy2000/math/blob/901801127d8a2cc074f1aa949d45ace9061f9687/research/gilbreath-cap-three-poisson-with-growing-interleaved-lag.md) and the [fixed-lag growing-budget intensity](https://github.com/eliottcassidy2000/math/blob/ab4ed84390cf3a67554ee9629276db7beda35fb8/research/gilbreath-interleaved-anchor-growing-erasure-budget.md) admit a common square-root correction with no bound on the interleave lag r. This controls the probability at one anchor; a growing-budget joint rarity proof is a separate step.

Use r independent stationary fair binary Markov lanes indexed by residue mod r. Each has stay probability a∈[η,1−η] for fixed η>0. The anchored reference word has bit 1 at site 0 and zeros at sites 1,…,k. Draw the lag edges (i,i+r) lying in [0,k], and let b_0 be the known probability of that reference word. Write h=(1−a)/a and let w_i be the **exact** ratio to b_0 when just site i≥1 is changed to 1: ordinarily h raised to its lag degree, except at site r if r≤k, where the edge to the predecessor contributes h^(-1) instead of h. Define
```
W = Σ_i w_i,
B = −(1/2) Σ_i w_i² + (h^(−2)−1) Σ_(i,j) w_i w_j,
```
where the last sum uses the lag edges whose two ends are in [1,k]. Uniformly in r≥1, a∈[η,1−η], and 0≤e≤C√k, the probability of a marked predecessor and at most e test marks is
```
b_0 W^e/e! · exp(B e²/W²) · (1+O_(η,C)(k^(−1/2))).
```
For fixed r and fixed a, e/√k→c gives correction exp((h^(−2)−3/2)c²) relative to b_0 W^e/e!: almost all sites have weight h² and almost all have one lag edge per site when counted without duplication. If r>k, the correction is exp(−c²/2), the fair IID falling-factorial factor. In particular the coefficient of e²/k need not be determined by the marginal mark density.

## Proof: the lane graph gives a uniformly analytic coefficient problem

For a flip set S in sites 1,…,k, its probability divided by b_0 is exactly
```
(Π_(i∈S) w_i) (h^(−2))^(number of internal lag edges with both ends in S).
```
A normal edge with both ends flipped keeps its original stay/flip status, so the two separate single-site factors for that edge must be removed; the marked predecessor is never flipped. The generating polynomial Z(z) of all weighted flip sets factors over the lag paths. The answer uses [z^e] Z(z)/(1−z).

Set c_0=h^(−2). On a single path, let R_i be the ratio of the prefix partition function with its last site occupied to the one with that site empty, and start with R_0=0 at the path's left boundary. Then
```
R_i=z w_i (1+c_0 R_(i−1))/(1+R_(i−1)),
Z_path(z)=Π_i(1+R_i).
```
Since all weights and c_0 lie in fixed positive compact intervals, a sufficiently small disk in z makes induction give |R_i|≤1/4, uniformly in path length. The analytic branch log Z=Σ_paths Σ_i log(1+R_i) is therefore bounded by O_η(k) on this disk and has Taylor coefficients bounded by k times a geometric sequence. Its linear coefficient is W, and the quadratic coefficient is B: the two-mark coefficient is Σ_(i<j)w_i w_j plus the displayed edge interaction term, from which log Z subtracts W²/2.

Now W is bounded above and below by positive constants times k, and B=O_η(k). Write log Z=Wz+Bz²+H(z). At t=e/W the absolute coefficient norm of H is O_η(k t³). The [curvature convolution estimate](https://github.com/eliottcassidy2000/math/blob/9582da0446c317d4046fe10241572bc627db1098/research/gilbreath-markov-wall-growing-erasure-square-root-correction.md) applies directly: after dividing the [z^e] coefficient by W^e/e!, a multiplier J(z) contributes Σ J_j(e)_j/W^j, of absolute size at most its coefficient norm at t. Replacing exp(H)/(1−z) by 1 costs O_η(t+k t³) times exp(|B|t²)=O_(η,C)(1). Replacing (e)_(2j) by e^(2j) in the remaining quadratic exponential costs O_(η,C)(e/k), by the repeated-draw bound binom(2j,2)e^(2j−1). This gives exp(B e²/W²) with relative error as stated, including e=0 exactly.

This is an explicit intensity on the interleaved comparison model; it gives no arithmetic estimate for consecutive prime gaps.
