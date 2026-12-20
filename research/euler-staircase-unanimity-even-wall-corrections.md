# Exact even-size wall corrections for the absolute unanimity probability

Write s=2m, use α=2β−2, and set H=α+2m=2(β+m−1). The [Cauchy unanimity product](https://github.com/eliottcassidy2000/math/blob/4fbc3e89da79ea178a1ed302fe6b6d2656d1f7d6/research/euler-staircase-moving-wall-unanimity-rate.md) gives an elementary all-orders expansion in the strong wall, without conditioning on a balanced sector. Put D_m=∏_(a,b=1)^m |2a−2b−1|. For H≥4m,

    log P(unanimous)
      = (1−2m)log 2 + 2log D_m − 2m² log H
        + 2m²(m²−1)/(3 H²)
        + 4m²(m²−1)(2m²−3)/(15 H⁴)
        + O(m⁸/H⁶).

In particular if β/m²→c>0, the absolute probability, divided by its shifted leading product 2^(1−2m)D_m²/H^(2m²), tends to exp(1/(6c²)). This independently computes the numerator correction in [Hadamard's relative defect law](https://github.com/eliottcassidy2000/math/blob/6425d635d1fcd33c36f607bfd8ebec2d010ef1a9/research/hadamard-staircase-quadratic-wall-quartic-defect-correction.md) at the extreme defect δ=1. The two formulas agree because the balanced sector has probability tending to one at this scale. In the Laguerre derivation, the extreme-sector residual has exponent 1/(3c²) and the balanced-sector residual removes 1/(6c²), leaving the same exponent as the absolute Cauchy product. An unshifted rate would not give this check.

Proof. For odd i=2a−1 and even j=2b, the centered denominator displacement is T_(a,b)=i+j−1−2m=2(a+b−m−1). It is exactly symmetric under (a,b)↦(m+1−a,m+1−b). Pair opposite signs in log(1+T/H): the sum of −2 log(1+T/H) is exactly the sum of −log(1−T²/H²). Thus every odd-power correction vanishes, and each even-power correction has positive sign. The first two are ΣT²/H² and ΣT⁴/(2H⁴). The second and fourth moments of 2(a−(m+1)/2) under a uniform a are (m²−1)/3 and (m²−1)(3m²−7)/15 by the ordinary power sums. Independence of a,b gives the displayed coefficients. Finally |T/H|≤1/2, so the remaining series is bounded by a constant times Σ|T/H|⁶. The calculation is inside the radius-first model, not a claim about primes.
