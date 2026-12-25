# First-hit loss spectrum is a singular continuous fractal of box dimension 2/3

2026-12-25. Consequence of [the ladder overshoot multiplier](https://github.com/eliottcassidy2000/math/commit/0febd13a73657efb4304d35b9ad76dca9d5b28e8). This concerns the distribution of normalized formal first-hit counts, not orbit descent.

Put α=log₂3, a=α−1, p=1/α, q=1−p, δ_k={αk}. Let D be the overshoot of the centered (+1 with probability q, −a with probability p) walk on first strict negative passage, H(u)=P(D≥u). For the first-hit/Catalan-type ratio R_k=F_k/(binom(floor(αk),k)/floor(αk)), the previous proof gives R_k=H(δ_k)+O(k^(−1/2)). The positive atoms of D have precisely the losses δ_k≤a, with weight h_k=F_k p^k q^(K_k−k). All such weights are positive, and at the last-step endpoint δ_1=a the atom has mass p. Because the rotation α is irrational, the other atoms are dense in (0,a).

**Theorem.** On eligible depths (δ_k<a), the empirical distribution of R_k converges to the law of H(U) with U uniform on (0,a). This is a singular continuous probability law supported on a compact Cantor-type set C⊂[p,1], of exact upper and lower box dimension 2/3. Its Hausdorff dimension is at most 2/3; no equality is claimed. On all depths the empirical law adds an atom 1−a at zero and weights the singular continuous component by a.

Proof: irrational rotation equidistribution and the uniform asymptotic imply convergence against every continuous function of R_k. H is monotone with countably many discontinuities, so composition with a continuous function is Riemann integrable. On (0,a), H is strictly decreasing because its jumps are positive and dense. Thus the pushforward of uniform measure has no atoms. Let C be the closed range of H on (0,a), including one-sided limits and endpoints p and 1. Each internal atom δ_k creates one complementary open interval of length h_k; their disjoint total length is 1−p. The complement is open and dense and the closed range has Lebesgue measure zero. It is perfect, since approaching either side of each phase yields strictly distinct values and the mass of atoms in a shrinking punctured interval tends to zero. Hence the limiting law is singular continuous with this precise support, not continuous density plus small noise.

By the earlier one-big-jump law and Stirling, uniformly on all eligible large k,
```
h_k = c H(δ_k) k^(−3/2)(1+O(k^(−1/2))),
c = [α sqrt(2π q)]^(−1).
```
Indeed binom(K_k,k)p^k q^(K_k−k)≈1/sqrt(2π k q), and K_k≈αk. Since p≤H≤1 on eligible depths the relative error is uniform. Therefore the gap lengths, sorted by size, are Θ(j^(−3/2)); the inner gaps correspond exactly to eligible k≥2. For an ε-neighborhood C_ε in R, its length is
```
|C_ε| = 2ε + Σ_(internal gaps) min(2ε,h_k).
```
This identity follows by filling ε from both ends of every removed interval. Split the sum at k≈ε^(−2/3) and use equidistribution of the eligible indices: the sum is Θ(ε^(1/3)). This proves both box dimensions are 2/3.

There is even exact Minkowski content. Define N(t)=#{internal gaps of size >t}. Then
```
t^(2/3) N(t) → L = c^(2/3) ∫_0^a H(v)^(2/3) dv.
```
Proof: set M=(c/t)^(2/3). For k/M bounded away from zero, h_k>t is equivalent up to uniform vanishing error to (k/M)^(3/2)<H(δ_k), with δ_k∈(0,a). The pairs (k/M,δ_k) converge in rectangular empirical measure (normalize by M) to Lebesgue on every fixed rectangle, using ordinary irrational rotation equidistribution separately on consecutive index intervals. The region below the graph H(v)^(2/3) has boundary measure zero because H is monotone; truncate k/M near 0 at arbitrarily small positive value. Large k/M cannot pass. This proves the limit. Integrating N over t in [0,2ε] then gives
```
|C_ε| ∼ 3 L (2ε)^(1/3).
```
No distributional arithmetic hypothesis stronger than irrationality is needed for box dimension or Minkowski content. A Hausdorff lower bound would require control of gaps in phase rotation at *all* scales, rather than just the multiset of deleted interval lengths. The claim is not that C is the conventional middle-third Cantor set.

## Structural dictionary with earlier repository work

- [Fibonacci anyon / Arnold tongue staircase session](https://github.com/eliottcassidy2000/math/blob/8220b8771007c298a1da414377d0a6e65fd1192f/05-knowledge/results/fibonacci_anyon_arnoldi.out): here the rotation number is fixed irrational; the ladder masses cut out intervals in the *observable* range. Thus the inverse distribution is a continuous singular measure from arithmetic phase sampling, not a mode-locking theorem about an evolving circle map.
- [Christoffel/Blaschke/LRC atlas](https://github.com/eliottcassidy2000/math/blob/8220b8771007c298a1da414377d0a6e65fd1192f/05-knowledge/results/kaczmarz_christoffel_blaschke_lrc_macmini_20260701.out): three-gap rotation phase controls the ordering, while the magnitude of the removed gaps comes from the 3/2 ballot exponent, not from a finite runner covering.
- [Adaptive inverse dial](https://github.com/eliottcassidy2000/math/commit/6b6ae108738086be8e4d43923a7a5728bc42585d): a worst-case prefix integrality certificate and the singular law of first-hit counts are different observables on the same dyadic/ternary ingredients. The 2/3 dimension is not the dimension of a Collatz orbit or an exotic smooth structure.
