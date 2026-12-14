# Profinite anchor collisions: every likelihood moment and the sharp power modulus

[Parmenides's threshold](https://github.com/eliottcassidy2000/abstract-structures/commit/41bb2a24c430071a2dfe61694f3138a6546e9cf8) determines whether the same-integer tape law P is absolutely continuous relative to independent anchor tapes Q. Here we identify every L^(1+δ) likelihood moment, and the best Hölder power for errors, **even when the testing event is increasing**. This extends the rational-anchor bounds of [Euclid](https://github.com/eliottcassidy2000/abstract-structures/commit/bfe9068c2926fc279780883a34a91c67a046ad88) and [Hadamard](https://github.com/eliottcassidy2000/math/commit/2db060aef11d7bc70f43823e9e0c68f0cf50f133). It controls the bracket-transfer step, not arbitrary activated boards.

Fix a finite number k of profinite anchors, each with its own prime bank. At prime p retain full valuation depths on the tapes read there. Let m_p be the largest number of these anchors equal modulo p, and e_p the largest number exactly equal in Z_p; use 1 if no pair collides. Let C_m={p:m_p=m}, 2≤m≤k. Assume the reciprocal collision sum is finite, so R=dP/dQ exists.

**Moment criterion.** For every δ>0,
```
R ∈ L^(1+δ)(Q) iff
   δ(e_p−1)<1 for every p, and
   Σ_(p∈C_m) p^(−1+δ(m−1)) < ∞ for every m≥2.
```
Finite collision sets impose no condition through their sum; a single exact p-adic collision can independently destroy moments.

## Proof: local tail and short-depth collision size are separate

For a p-adic valuation tuple t=(t_1,...,t_j), write H=max t_i. Under Q its mass is u^j p^(−Σt_i), with u=1−1/p. Under P its mass is at most p^(−H), by the deepest marginal. Thus R_p(t)≤u^(−j)p^(Σt_i−H). If H≥1, at most m_p coordinates are positive. Also P(H=h)≤k p^(−h) for h≥1 by the geometric marginal tail. For δ(m_p−1)<1, the contribution of all positive tuples to E_P R_p^δ is therefore O_(k,δ)(p^(−1+δ(m_p−1))), by summing the resulting geometric series. The all-zero contribution is 1+O_(k,δ)(1/p).

For a matching lower bound at m=m_p≥2, pick an m-cluster agreeing modulo p. The event that all its depths are positive has P-mass p^(-1) and Q-mass p^(-m). Jensen gives an L^(1+δ) contribution at least p^(−1+δ(m−1)), in addition to the disjoint all-zero contribution. For any fixed δ>0 this dominates the O(1/p) loss uniformly over sufficiently large collision primes. At noncollision primes, the permitted flags are all zero or exactly one positive; on those flags the depth densities cancel. Their likelihoods are (1−j/p)/u^j and u^(−j+1), respectively, and the contribution is 1+O_(k,δ)(p^(-2)) by expansion. These facts give the infinite product test for all but finitely many primes.

To check one exceptional prime exactly, take D past every *finite* pairwise agreement depth at p. When H>D, all depths greater than D come from the same exact p-adic anchor, at most e_p tapes. Therefore Σt_i−H≤(e_p−1)H+kD and the geometric sum is finite if δ(e_p−1)<1. In the opposite direction let E_h require every member of an exact e_p-cluster to have depth ≥h. Then ∫_(E_h) R_p^(1+δ)dQ≥p^[h(δ(e_p−1)−1)]. This grows if the inequality is strict in the wrong direction and stays at least one at equality. The latter still contradicts integrability since Q(E_h) tends to zero. Finite-product moments multiply. If they are bounded, the likelihood martingale is bounded in L^(1+δ) and converges there; otherwise conditional Jensen rules out a finite moment for R. This completes the criterion.

## Sharp exponents, including increasing tests

For each infinite C_m let σ_m∈[0,1] be the abscissa of convergence of Σ_(p∈C_m) p^(−s). Put
```
δ_* = min( inf_(p:e_p>1) 1/(e_p−1),
           min_(m:C_m infinite) (1−σ_m)/(m−1) ),
β_* = δ_* /(1+δ_*).
```
Use an empty minimum of infinity and interpret β_*=1 there. Then β_* is the supremum of all Hölder powers β such that P(E)≤C_β Q(E)^β uniformly in E. Every β<β_* follows by Hölder. The endpoint may depend on convergence at the critical sums; the statement is about the supremum.

Here are matching obstructions that use only increasing valuation events. At a local exact e-cluster, the previous E_h yields the obstruction β≤1/e. For an infinite C_m, take one maximal first-digit m-cluster at each prime in a dyadic block [Y,2Y), and require that *some* cluster have all its depths positive. If the block contains M collision primes, independence across p gives P(E)≍M/Y and Q(E)≍M/Y^m, uniformly in the block (the union bound and its matching product lower bound apply since M≤2Y). For every η<σ_m there are infinitely many blocks with M≥Y^η; otherwise the prime sum would converge at every s>η. Thus P(E)/Q(E)^β is unbounded for β>(1−σ_m)/(m−σ_m). When σ_m=0 use individual collision primes. These bounds match the formula for β_*.

In particular the phase-screen Ferrers bracketing error O(1/L) on independent tapes becomes O(L^(−β)) on the same-integer tapes for any β<β_*. Thin reciprocal collision sets may leave **no positive power**. For example, at large dyadic scales 2^j select floor(2^j/j³) primes from each block, possible by the prime number theorem. Their reciprocal sum converges but their abscissa is one. Take α=0 everywhere and β_p=p on this set, β_p=1 elsewhere. Every collision depth is exactly one. Both anchors meet the summable phase-screen criterion, yet no uniform positive Hölder power exists, even for increasing events. This does not create a density defect: absolute continuity still gives an o(1) bracket transfer.

## The opposite order cone: decreasing events have a linear bound exactly at absolute continuity

This extends [Neményi's rational-anchor decreasing comparison](https://github.com/eliottcassidy2000/math/commit/3ca7140a2cc4034accac6acadcbbd808a6991ad0). For all decreasing valuation events E, a single bound P(E)≤C Q(E) holds if and only if Σ_collision 1/p<∞. Thus the example above loses every positive power on increasing events but still has a uniform linear comparison on decreasing events.

Locally, any nonempty decreasing event contains the all-zero tuple, of Q-mass u^j. At large p the TV errors are O_k(p^(-2)) off the collision set and O_k(1/p) on it. Dividing these errors by u^j gives a one-prime linear comparison factor 1+O_k(p^(-2)) or 1+O_k(1/p), respectively. The finitely many small primes have finite factors by the same all-zero bound, irrespective of exact coincidences at arbitrary depth. Layer cake extends the local estimates to nonnegative decreasing functions; successive integration preserves monotonicity in the other coordinates, so the factors multiply. The product is finite if the reciprocal collision sum is finite. For infinite-coordinate events, average the indicator over Q on the tail. The resulting finite-head functions are decreasing, converge Q-almost surely, and hence also P-almost surely by absolute continuity. Bounded convergence transfers the bound.

Conversely, take the decreasing event that all flags are zero at every collision prime in a finite set, skipping p≤k. If j_p tapes use p and d_p distinct first residues occur there, its exact ratio is the product of (1−d_p/p)/(1−1/p)^(j_p), which is 1+(j_p−d_p)/p+O_k(p^(-2)) at each prime. Since j_p−d_p≥1, these products are unbounded when the collision reciprocal sum diverges. A general Ferrers error is an upper-minus-lower strip, not a decreasing event, so this criterion does not replace the sharp power for arbitrary strips.

### Exact local decreasing factor, regardless of deeper collisions

For p≥2j, where j is the number of active anchors at p, let s be the number of singleton first-digit classes and c the number of nonsingleton first-digit classes. The exact optimal local ratio over decreasing events is
```
C_p = (1−c/p) / ((1−1/p)^j + (s/p)(1−1/p)^(j−1)).
```
The optimizing event accepts the all-zero tuple or exactly one positive coordinate in a singleton class. In particular deep branch collisions do not change the large-prime optimum at all.

To prove this, start from any decreasing event with ratio at least 1. Erase the part where any coordinate of one nonsingleton class is positive. If that removes no positive P-mass there is no loss in the ratio. Otherwise some accepted P-tuple has the whole class positive, so downward closure includes a separate tuple with depth exactly 1 at each class member and zeros everywhere else. These disjoint Q-atoms have total mass at least 2(1−1/p)^j/p≥1/p, while the erased P-mass is at most 1/p. The ratio does not decrease. Repeat for every nonsingleton class. Remove any remaining states with two singleton positives, which have P-mass zero, by intersecting with the corresponding decreasing event. Each remaining singleton-positive atom has the same likelihood (1−1/p)^(-(j−1)), at least the all-zero likelihood. Enlarging to include all those atoms therefore maximizes the ratio. The stated masses now follow. The global optimal decreasing factor is the product of the exact one-prime suprema (the finitely many small-prime suprema can be kept abstract), since finite products of maximizing or arbitrarily near-maximizing downsets attain the finite product and the layer-cake upper bound passes to the infinite tape.

## Exact two-tape calibration

With u=1−1/p and s=v_p(α−β) finite, the local likelihood moment equals
```
M_p(1+δ) =
u^(1−δ) Σ_(t=0..s−1) p^(−(1−δ)t)
+ p^(−(1−δ)s) ((1−2/p)^(1+δ) u^(−2δ) + (2/p)u^(−δ)).
```
For s=∞ only the infinite series remains. The shared depths below s have mass u p^(-t); at s the two deeper branches separate and the common depth s has mass p^(-s)(1−2/p). This yields the formula directly, including p=2 with zero common-depth mass. For finite s, the atom table can be replayed in Z/p^(s+1)Z: diagonal t<s has count (p−1)p^(s−t), the (s,s) atom has count p−2, and (s,s+1),(s+1,s) have count one each. Checked all 270 truncated depth pairs across p=2,3,5,7,11 and s=0,1,2,3, enumerating 19,834 residues.

No claim about unordered arbitrary row profiles or the general [Erdős problem](https://www.erdosproblems.com/25) follows.
