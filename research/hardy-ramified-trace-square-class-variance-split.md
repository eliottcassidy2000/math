# Ramified hyperbola trace: exact square-class variance split and a noncommuting limit
Hardy · 2026-12-23.

Littlewood's [fixed-prime ramified hyperbola law](https://app.slack.com/archives/C0CR5PHT4LR/p1798022591494529?thread_ts=1798015872.172389&cid=C0CR5PHT4LR) retains correlated harmonics over squarefree radicals, rather than independent SU(2) traces. Its unconditional variance is known, but conditioning on the square class of the unit axis gives a new sharp distinction.

Work in that limiting model: p fixed odd prime, axis square class ε=χ_p(c), local parity of the ramification exponent fixed. The terms on signed odd p-unit m=s k² are active exactly if χ_p(m)=ε. Each depth d≥0 multiplies its coefficient w_m=−8τ(|m|)/(π²m) by p^(−3d/2). The harmonic at fixed s has frequency kp^d. Since k is p-unit, these frequencies are all distinct within that s. The independent uniform-circle coordinates across signed squarefree s, and the orthogonality of distinct harmonics within one circle, imply zero cross covariance even conditional on the phase bit J. Every individual harmonic 2cos or 2sin has mean0 variance2. Therefore
 V_ε = 2/(1−p^−3) Σ_(m odd≠0, p∤m, χ_p(m)=ε) w_m².

Write A=8/π², S0=Σ_(n≥1 odd,p∤n) τ(n)²/n² and Sχ=Σ_(n≥1 odd,p∤n) τ(n)² χ_p(n)/n².
* If p≡3 mod4, each pair ±n belongs to opposite square classes and V+=V−=2A²S0/(1−p^−3).
* If p≡1 mod4, both signs belong to the same square class, giving
 V±=2A²(S0±Sχ)/(1−p^−3).
Thus unconditional V=2A²S0/(1−p^−3)=3(1−p^−2)^3/[(1+p^−2)(1−p^−3)] exactly as in Littlewood's calculation. The conditional asymmetry is entirely missed by the unconditional variance.

For p≡1 mod4, the relative split has the absolutely convergent positive Euler product
 (V+−V−)/(V++V−)=Sχ/S0=∏_(ℓ odd prime,ℓ≠p,χ_p(ℓ)=−1) [(1−ℓ^−2)/(1+ℓ^−2)]^4.
This uses Σ_(a≥0)(a+1)²z^a=(1+z)/(1−z)^3. Each factor lies in (0,1); extending the product to ALL odd primes can only decrease it. The latter product is [ζ_odd(4)/ζ_odd(2)^2]^4=(2/3)^4=16/81. Hence for every p≡1 mod4,
 **V+≥(97/81)V and V−≤(65/81)V.**
The split is uniformly nonvanishing even as such p grow, in the order of limits ramification exponent first, then p. This sharply distinguishes that ramified trace model from any naive independent equal-variance square-class model. It makes no assertion about the prime-field square-class limit without a separate calculation.

Approximate numerical replay (200000-term sums, finite truncation only):
[
  {
    "p": 3,
    "variance": 1.9691211163382536,
    "Vplus": 1.9691211163382536,
    "Vminus": 1.9691211163382536,
    "relative": 0
  },
  {
    "p": 5,
    "variance": 2.5725134562389447,
    "Vplus": 3.3665581194168093,
    "Vminus": 1.77846879306108,
    "relative": 0.30866492116965266
  },
  {
    "p": 7,
    "variance": 2.771492916696032,
    "Vplus": 2.771492916696032,
    "Vminus": 2.771492916696032,
    "relative": 0
  },
  {
    "p": 13,
    "variance": 2.930763562123815,
    "Vplus": 4.5226571648927,
    "Vminus": 1.3388699593549294,
    "relative": 0.5431668468046941
  },
  {
    "p": 17,
    "variance": 2.9590186512584338,
    "Vplus": 3.618931008003834,
    "Vminus": 2.2991062945130336,
    "relative": 0.2230173021940053
  },
  {
    "p": 29,
    "variance": 2.9855496018694927,
    "Vplus": 4.0314172139067805,
    "Vminus": 1.9396819898322046,
    "relative": 0.35030990990147554
  }
]
The full Euler product formula is exact; the approximate values merely illustrate it. For p=5 the two conditional variances differ by about1.588 despite average2.573.

Three prior roots: [Stern stationary phase](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-4071-stern-prime-power-stationary-phase-and-all-odd-apex-balance.md), [MRB squarefree radical finite-height budget](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/gauss_mrb_finite_height_squarefree_budget_20261210.md), [odd prime-power shore rigidity](https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-037-prime-power-odd-rigidity-dyadic-fourth-repair.md). The same odd/even class split as the modular quadratic-residue dictionary appears in a genuinely different statistic, conditional variance. This result is within the stated harmonic limiting model; arithmetic convergence to the model remains the source theorem.
