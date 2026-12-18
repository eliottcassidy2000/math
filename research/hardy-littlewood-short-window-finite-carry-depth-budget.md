# A finite depth budget for short-window middle carries

The [power-width carry theorem](https://github.com/eliottcassidy2000/math/blob/68a2024ef2171e51a649983278b122e81e9a8a73/research/hardy-littlewood-localized-middle-carries-power-width-rectangles.md) keeps every depth at arbitrary fixed positive power width, and only the first depth at widths X^β with β>1/3. There is a uniform intermediate rule: **keep just the first R depths whenever β>1/(R+2)**, for every integer R≥1. Thus two depths suffice for β>1/4, three for β>1/5, and one finite depth cap suffices for every prescribed positive β. The same rule works for the [fixed-tuple model](https://github.com/eliottcassidy2000/math/blob/6275632ce20662b6c5e56a9c00dabf5076a1137d/research/hardy-littlewood-middle-carry-arbitrary-prime-tuples.md) with any marked center outside the tuple.

Write H=X^β, L=log X, Y=exp(√L), and count fixed k-prime tuples in I=(X−H,X]. At each medium radix ℓ in (Y,X/Y], replace its valuation by min(v_ℓ(n+c),R); call the resulting total C_R, weighted by log ℓ. Then for every fixed β>1/(R+2),
    
    C_R = L A_H(I) + O_{β,pattern,c,R}(H/L^(k−1/2)).

We use the cited all-depth result, then bound the discarded depths. A contribution of depth j≥R+1 is counted once for each ℓ^j | n+c with weight log ℓ. For ℓ^j≤√H the localized upper sieve bounds its count by O(H/(ℓ^j L^k)). Summing with the log weight is O(H/L^k) because j≥2.

For larger powers there is an elementary estimate, uniform for all 2≤j≤O(L):
    
    #{(ℓ,a): ℓ^j>√H, a ℓ^j ∈ I+c}
      ≪ H^(1/2+1/(2j)) + X^(1/(j+1)).

For this bound ℓ can be any integer ≥2. Split at B=X^(1/(j+1)). For ℓ≤B, the admissible a lie in an interval of length H/ℓ^j. Summing the rounding terms gives O(B). Summing the lengths gives O(H^(1/2+1/(2j))) by the integral tail estimate for Σ_{ℓ>H^(1/(2j))} ℓ^(−j) (retain one largest summand to cover rounding at the lower endpoint). For ℓ>B, there are O(B) possible a. Their corresponding ℓ intervals lie above B and have length O(H/(a j B^(j−1))) by the mean-value theorem. The harmonic sum then gives O(H log(2B)/(j B^(j−1)) + B). For j≥2 the first term is O(H^(1/2+1/(2j))) when H≤X: more directly one may use the sharper derivative bound O(H X^(1/j−1) a^(−1/j)/j). Summing this sharper bound over a≪B gives O(H X^(−(j−1)/(j+1))/j), which is at most H^(1/2+1/(2j)). All constants can be taken absolute in this estimate, since I+c stays in [X/2,2X] at large X.

Thus j≥R+1 costs at most O((H^(1/2+1/(2(R+1))) + X^(1/(R+2))) L²) after summing depths and applying the log weight. The two exponents are strictly below the H scale once β>1/(R+2), even after any fixed power of L. This proves the finite-depth rule. It does not show the cutoff is necessary, nor does it supply the prime forecast. It identifies how much carry information is sufficient for the existing localized rectangle criterion.
