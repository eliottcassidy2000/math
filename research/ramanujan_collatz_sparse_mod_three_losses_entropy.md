# Collatz interval occupancy with a small rate of mod-3 table-mark loss

In the [marked-block occupancy bound](https://github.com/eliottcassidy2000/math/blob/312024453a59e239b2c867f51d0d05c1ca28d3e8/research/ramanujan_collatz_persistent_table_orbit_entropy_0629.md), there are no even distances between consecutive odd shortcut times. Each even distance is one loss of the mod-3 mark: at an odd-to-odd step with exponent j, the new table label is divisible by 3 exactly when j is odd, independently of the incoming label. We now allow a uniform low density of losses, rather than requiring a perfect block. This remains separate from the unrestricted first-crossing [clock-multiplicity issue](https://github.com/eliottcassidy2000/math/blob/44d55ffe521c4fa4a0449a4603efb00a26c7746e/research/heraclitus_collatz_marked_return_spacing_first_crossing_collisions_20261216.md): the proof below only charges fixed-time images.

**Theorem.** Fix 0<δ≤1/10 and k₀. In a nonrepeating finite or infinite signed shortcut segment, suppose every fully contained window of k≥k₀ shortcut steps has at most δk even gaps between consecutive ones in its parity word. In every height interval of length X the segment has
```
O_(δ,k₀)(X^Θ / log(2X))
```
visits. Write a=log_3(2), u=(1−a−δ)/2, v=a+u and l(x)=x log₂(x), l(0)=0. Then Θ=l(v)−l(u)−l(δ)−l(a−δ). Examples:
- δ=0.01: Θ=0.692438425
- δ=0.05: Θ=0.825603066
- δ=0.1: Θ=0.911328028

The loss assumption is on **every sufficiently long contained window**, not on overall or asymptotic frequency alone. It applies also to a finite tested block with a uniform local bound and permits clusters of at most O(k₀) faults. Constants are independent of height location, segment length and sign. It does not say that every orbit has low loss rate.

## A two-coordinate entropy charge

For a k-letter word with o≥1 ones and r even gaps between consecutive ones, choose the r interior zero runs with odd size: binom(o−1,r) choices. Choose the leading and trailing zero remainders b,c∈{0,1}. The remaining zeros are D=(k−o−r−b−c)/2 dimers, distributed over o+1 gaps in binom(D+o,o) ways when D is a nonnegative integer. Sum over b,c. This checks r separately from o: a lost mark consumes a zero **and** singles out one of the gaps.

Write ρ=o/k, λ=r/k. Stirling yields exponential rate
```
E(ρ,λ) = l(t)−l(s)−l(λ)−l(ρ−λ),
s=(1−ρ−λ)/2, t=ρ+s.
```
For ρ≥a−O(1/k) and 0≤λ≤δ≤1/10 the maximum is at the lower ρ boundary and upper λ boundary. In the interior the sign of the ρ derivative is the sign of sqrt(s*t)−(ρ−λ); for ρ≥0.62, s≤0.19, t≤1 and ρ−λ≥0.52 make it strictly negative. At the lower ρ endpoint (within 0.62–0.65 for large k), the λ derivative has the sign of (ρ−λ)sqrt(s/t)−λ, which is positive throughout 0<λ≤0.10. The maximum is strictly separated from all points outside a fixed small corner neighborhood. In that neighborhood both binomial factors have parameters bounded away from their degenerate ends, so Stirling supplies 1/k, rather than 1/sqrt(k). Both derivatives are bounded away from zero there. Hence geometric summation of the lattice distances from the corner gives at most O_(δ,d)(2^(kΘ)/k) words with o≥a k−d and r≤δk. Outside the neighborhood the exponential gap pays for the O(k²) choices. Rounding the corner only changes a constant.

This word estimate is sharp up to constants: take o within O(1) of the cutoff, r within O(1) of δk and suitable parity remainders, and use the lower Stirling bound. That shows sharpness for this **word count**, not for orbit occupancy.

## Use the same orbit, not the population of possible endpoints

At k=floor(log₂ X) each high word has at most two representatives in the interval by the parity-cylinder bijection. For finite blocks discard their last k states. On the remaining low cohorts with fixed o≤a k−d, the k-step map injects into a translated interval of length at most X*3^(−d−j)+C X^gamma, where j=floor(a k−d)−o and gamma=log₂(3/2)<1. In the original segment the same local bound still controls every eligible window. Thus, with Φ(X)=X^Θ/log(2X), the induction from the zero-loss slice applies: split target lengths at X^eta for gamma<eta<1, sum the small cohorts at cost O(log X)Φ(C X^eta)=o(Φ(X)), and bound the larger ones by a constant times Φ(X) sum_j(2*3^(−d−j))^Θ. For large fixed d this last sum is sufficiently small. Absorb the high words, the last k states and bounded lengths in the induction constant. No independence of overlapping windows is assumed.

At δ=0 the marked coefficient has only one binomial factor and the previous sqrt(log X) denominator applies. The positive-δ bound has a larger power, with smooth limit 0.629127… as δ→0 but a different logarithmic prefactor. The missing step remains an unconditional restriction on loss rates along a single escaping orbit.
