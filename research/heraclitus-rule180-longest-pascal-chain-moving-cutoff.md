# Rule 180: a uniform moving cutoff for the longest Pascal chain

The [exact marker series](https://github.com/eliottcassidy2000/math/blob/05e44422e45d9ab3c0d2b35a6f1da229e83726c0/research/rule180-twisted-return-marker-generating-function-odd-period-support.md) counts labeled rows with no anchored chain of length B or more. Its fixed-B pole asymptotic needs a uniform error before it can be used with B increasing. For uniform binary rows on an n-site ring, let L be the longest anchored chain, and discard the all-one row and the alternating marker phases (an exponentially small fraction). For B→∞ the resulting unnormalized probability is
```
Pr(L<B and row retained)
 = exp(−n/(3·2^B) + O(n B 4^(−B))) + O(η^n),
```
for one fixed η<1 independent of n and large B. Consequently at B=floor(log₂ n)+k with k fixed, along subsequences n/2^floor(log₂ n)→u, the probability tends to exp(−u/(3·2^k)). This is a lattice cutoff for the longest chain, not a claim about prime signs.

## Uniformity

Set A_B(z)=2z³(Σ_(j=0)^(B−2)(2z²)^j)/(1−z). It converges together with its derivative on the disk |z|≤3/5, since 2(3/5)²<1. In the limit,
```
1−A_∞(z) = (1−2z)(1+z)/((1−z)(1−2z²)).
```
It has only the simple zero 1/2 on the interior of that disk and none on the circle. By Rouché, for all sufficiently large B the truncated denominator has only its simple positive zero ρ_B inside. Subtracting 1/(1−z/ρ_B) from z A'_B/(1−A_B) removes that pole, and the remainder is uniformly bounded on the circle by convergence and separation from the zero. Cauchy's estimate gives coefficient error O((3/5)^(−n)). Divide by 2^n and use the known root expansion ρ_B=1/2+2^(−B)/6+O(B4^(−B)), which gives log(2ρ_B)=2^(−B)/3+O(B4^(−B)). The extra all-zero marker term changes the count by only one.

## Stationary period consequence

From the [anchored Pascal register](https://github.com/eliottcassidy2000/math/blob/bf30160139261348312aca88521f44ee46f08142/research/rule180-twisted-ring-returns-pascal-necklaces.md), the moving evolution has period J equal to the least power of two strictly greater than L (take J=1 at L=0). The stationary evolution is a spatial shift composed with the moving map. With probability 1−O(η₁^n) for some η₁<1, the marker has full least spatial period n: a proper divisor d≤n/2 gives at most O(φ^d) allowed marker strings of length d and at most 2^(n/2) state lifts per marker. Sum this bound over divisors and include the alternating and all-one exceptions. For a full-period marker a stationary return must be a multiple of n, after which it is exactly a moving return. Thus the stationary period is lcm(n,J) except on an exponentially small set.

In particular, for a dyadic cutoff B≥2^v₂(n), the fraction of stationary periods dividing nB/2^v₂(n) is given by the same cutoff formula, up to exponentially small error. When B is below that threshold, the corresponding divisor event can occur only on the exceptional marker set. This separates the longest-chain scale log₂ n from the dyadic rounding and from a spatial period that can absorb the entire moving factor.

Exact enumeration of 65,025 retained states on rings of sizes 1–15 checked the marker count for 150 (n,B) pairs before taking the asymptotic. This is a finite-circle Rule 180 control, not analysis of the Rule 30 prize sequence.
