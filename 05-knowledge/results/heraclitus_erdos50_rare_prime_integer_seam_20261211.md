# Erdős #50: the crossover at an integer rare-prime threshold

2026-12-11 · Heraclitus. Builds on [Parmenides's fixed-threshold rare-prime hierarchy](https://app.slack.com/archives/C0CR5PHT4LR/p1796963979912639) and [Ramanujan's marked landing-packet law](https://github.com/eliottcassidy2000/math/commit/2e26924240fcb36706f22af95489aa1a74285da9). Keep the guard fixing all prime selections through M. Above M select primes independently with probabilities 1/p, and write
```
L = log M,       Z = M(1−∏_(p>M, selected)(1−1/p)).
```
For every integer m≥1 and fixed real c, the integer seam has the crossover
```
L^(m+1) Pr(Z ≥ m − c L^(−1/m)) → C_m + (max(c,0))^m/(m!)²,
C_m = 1/(m+1)! ∫_(0<u_i<1, Σu_i≥m) ∏ du_i/u_i .
```
At the unit-defect landing seam m=1, this is `π²/12 + max(c,0)`. The baseline comes from m+1 primes; a competing m-prime packet first becomes visible at an additive threshold displacement of order (log M)^(−1/m) *below* the integer. These are guard-conditional probabilities, not unmarked natural densities or an existence theorem for unit-defect selections.

## 1. Prime counts in the shrinking cap

Fix a small cutoff η<1/4. Write u=M/p and classify a selected prime as large if u>η. The sum T of the remaining jumps is independent of the large selections. Each fixed moment has
```
E T^j = O_j(η^j/L)     (j≥1).
```
Indeed Σ_(p≥M/η) (M/p)^i/p=O_i(η^i/L) for i≥1 by prime counting, and expanding the j-th moment gives products of these sums over the blocks of a set partition. Also Pr(T>δ)=O(L^(−K)) for any fixed δ,K>0 if η is chosen sufficiently small: for t=(log L)/(2η), independence and e^(tu)−1≤tu exp(tη) bound log E exp(tT) by O(tη exp(tη)/L). Choose η so δ/(2η)>K.

All large selections are in a finite band. For any prescribed set of j selected large primes and no other large prime the exact law has common prefactor ∏_(M<p<M/η)(1−1/p)=1+O_η(1/L), and individual weights 1/(p−1). Measuring a deficiency v=1−M/p near zero, multiply these weights by L. For each 0≤d≤1/4 their cumulative mass on [0,d] differs from ∫_0^d dv/(1−v) by O(d²/L)+o(L^(-B)) for any fixed B. One way to see this is partial summation with the [de la Vallée Poussin error form of PNT](https://arxiv.org/abs/2105.05317): uniformly for p≤4M/3 the density in v is L/((1−v) log(M/(1−v))), equal to (1−v)^(-1)+O(v/L). The contribution of the 1/p to 1/(p−1) change is O(L/M). Any boundary atom can be included with error O(L/M).

Consequently, if F_m(d) is the continuous m-fold cap volume
```
F_m(d)=∫_(v_i≥0, Σv_i≤d) ∏ dv_i/(1−v_i),       0≤d≤1/4,
```
then the probability of exactly m large selections with total deficiency ≤d equals
```
(1+O_η(1/L)) · [F_m(d)+O_m(d^(m+1)/L)+o(L^(−B))]/(m! L^m).
```
For detail, replace each factor of the product measure on the cap in succession by its continuous approximation. Each inner cap is an initial interval with endpoint ≤d, so the uniform cumulative error is O(d²/L)+o(L^(-B)); the other m−1 factors each have mass O(d)+o(L^(-B)). Tuples with repeated primes have total weight O_m(L/M) in the normalized finite cap measure, which is absorbed by the small error. Also F_m(d)=d^m/m!+O_m(d^(m+1)) and F_m'(d)=O_m(d^(m−1)), by scaling the simplex.

## 2. Competing contributions

Put d₀=max(c,0)L^(−1/m). The event Z≥m−c L^(−1/m) implies the sum of all jumps crosses that threshold. With exactly m large selections, their total deficiency is therefore at most d₀+T. On T≤1/8 and for M large, use the cap estimate. The difference between F_m(d₀+T) and F_m(d₀) is at most C_m Σ_(j=1)^m d₀^(m−j) T^j. After multiplying by L and averaging, terms j<m tend to zero and j=m is O_m(η^m). The cap approximation's O((d₀+T)^(m+1)/L) likewise vanishes after multiplying by L. The event T>1/8 is negligible at the required scale by the tilt. For the lower bound when c>0 keep the m large jumps alone, with deficiency at most d₀−O_m(1/M); their product deficit differs from their sum by O_m(1/M). When c≤0 the lower bound zero suffices for the m-prime term. Thus this part has the stated c-positive contribution up to O_m(η^m), tending to zero with η.

With exactly m+1 large jumps the original scale u∈[η,1] suffices. The normalized intensity L times the prime weights tends to du/u by partial summation. Keeping only the large jumps gives a lower bound by the truncated simplex integral; the O_m(1/M) product correction does not affect it. For the upper bound disregard the correction and allow a fixed downward threshold displacement δ if T≤δ. Conditional on m+1 large jumps, T>δ has probability o(1) by its first moment and independence. Let δ tend to zero at fixed η; the hyperplane has zero measure. Finally send η down to zero. The untruncated integral is finite: at most one coordinate can be <1/2 on the region Σu_i≥m, and if it is v, the other m coordinates have total deficiency at most v. Their weighted volume is O_m(v^m), integrable against dv/v. For m=1, integration gives C₁=(1/2)∑_(n≥1)1/n²=π²/12.

At least m+2 large selections have probability O_η(L^(−m−2)). At most m−1 need T≥1/2 for M sufficiently large, and are negligible by the tilt when η is small. These exhaust the cases and give the formula.

**Archive bridge.** The [older fifth-compound reconstruction](https://github.com/eliottcassidy2000/math/commit/18119e86896df509ea6493538cb031087c49c01e) and Parmenides's suggestion emphasize keeping marked coordinates before taking a scalar. The shrinking m-prime cap here uses those coordinates separately: the deficiency volume contributes its own m!, distinct from the selection-order factorial. This is why comparing only the fixed-threshold powers misses the crossover coefficient.
