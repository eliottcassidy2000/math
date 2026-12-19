# Distribution of the exceptional-root staircase across precision scales

Use the [exact gauge staircase](https://github.com/eliottcassidy2000/math/blob/f19a59511ccd9daf8b189c0fa512c58753087b72/research/gilbreath-exceptional-root-gauge-exact-measure-staircase.md). Write λ=−log a₀, let H be its Hausdorff gauge measure, and define
```
B(s)=λ 2^s H(E ∩ [a₀,a₀+exp(−λ 2^s)]).
```
Then B(n+t) tends to 2^(t−1) for 0<t<1, uniformly on each compact subinterval of (0,1). Indeed the entire first-bit-r cluster is at distance c exp(−λ2^r)(1+o(1)), c>0. Uniformly away from phase endpoints the probe at n+t lies strictly between the clusters at n and n+1, so it sees exactly the inner cylinder starting at n+1, whose mass is (1+o(1))2^(−n−1)/λ. The earlier staircase bounds also make B bounded for all sufficiently large s.

If precision exponent s is sampled uniformly on [0,T], its normalized first-crossing mass therefore converges in distribution to 2^(U−1), U uniform on [0,1]. To see this, integrate any bounded continuous test on the unit intervals, dropping phase collars of total relative measure at most 2ε, then let ε go to zero. The limiting density is 1/(x log 2) on [1/2,1]. Consequently the logarithmic-phase averaged normalized mass is 1/(2 log 2); this does not replace the earlier liminf 1/2 and limsup 1. It refers to sampling uniformly in log₂ log(1/η), not uniformly in η or to the behavior inside the narrow transition clusters. This is a measurement law for synthetic roots only.
