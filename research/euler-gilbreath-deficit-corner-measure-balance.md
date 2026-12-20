# A finite signed balance remains after the two divergent corner ledgers

Using [the large-total sawtooth law](https://github.com/eliottcassidy2000/math/blob/64bde12eb6ae86d62fafd908203422f3516287a4/research/gilbreath-deficit-corner-sawtooth-law.md), let A₀=−sΔ''(s)>0 and start at any fixed large regular total D₀. Write P(D) for the sum of slope jumps through D and N(D) for the integral of minus the classical curvature over the smooth pieces from D₀ to D. At a corner take the right slope. There are constants C₊,C₋ such that

    P(D) = A₀ log D + C₊ + O(D⁻¹),
    N(D) = A₀ log D + C₋ + O(D⁻¹),
    C₊−C₋ = M−G'(D₀).

Indeed subtract A₀/(m−1/2) from each jump. The residual series is absolutely convergent with tail O(D⁻²). The centered harmonic sum minus log D has a limit with O(D⁻¹) discrepancy, since the last index differs from D/s by O(1). This proves the first formula. The exact fundamental-theorem identity P(D)−N(D)=G'(D+)−G'(D₀) then proves the second and the constant difference. Thus both divergent ledgers have finite renormalized limits, not just bounded oscillation.

There is a second exact distinction. On [D₀,∞) the signed distributional curvature measure dG' has infinite total variation, but after weighting the *absolute* measure by D^(-p) it is finite for every p>0. For each p>0 its tail obeys

    ∫_(D,∞) U^(−p) |dG'|(dU) = (2A₀/p) D^(−p) + O_p(D^(−p−1)).

This follows by partial integration of the renormalized variation 2A₀ log D+C₊+C₋+O(D⁻¹). The signed weighted tail, in contrast, is O_p(D^(−p−1)) by integrating d(G'−M) and using G'−M=O(D⁻¹). This gives an exact leading-order contrast between counting the individual changes and retaining only their signed effect.

These are statements about the completed Gaussian coefficient atlas, not prime data.
