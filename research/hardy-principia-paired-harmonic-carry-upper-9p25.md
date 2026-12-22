# Paired harmonics lower the unrestricted cubic carry bound to 9.25

**limsup L_min(r)/r³ ≤ 37/4** in the unrestricted signed integer model. This improves the shared Chebyshev-U bound of about 9.472901 ([Shannon's proof](https://github.com/eliottcassidy2000/math/blob/28cd3b9fce5c6fffbae1fcffd9ad95639ee6bfea/research/shannon-principia-critical-carry-chebyshev-u-cubic-upper.md), [independent companion](hardy-principia-chebyshev-u-carry-upper-10.md)). It does not handle the pinned phase.

At exterior distance u, write η=arcosh(1+2u/M) and w_j=sinh(jη)/sinh η, with the values at η=0 taken by continuity. The exact interior weighted kernel in the companion proof is a sine sum with coefficients w_j, evaluated at one common angle (signs from the left endpoint can be absorbed by reflecting the angle). For each j in (r/4,r/2], pair j with 2j. These pairs are disjoint, and w_(2j)≥2w_j and w_j≥j. For every angle θ,
```
|sin θ|+2|sin(2θ)| ≤ 11/4.
```
Indeed with s=|sin θ| the left side is f(s)=s+4s√(1−s²). It is ≤2.5 for s≤1/2; for s≥1/2, f″(s)=4s(2s²−3)/(1−s²)^(3/2)≤−2. The upper quadratic at s=3/4 gives f(3/4)+f′(3/4)²/4<11/4, using √7<2.646 and 0<f′(3/4)=1−2/√7<0.245. Thus each pair loses at least w_j/4 relative to the sum of the independent maxima. The total uniform loss is at least (1/4)Σ_(r/4<j≤r/2)j=(3/128)r²+O(r).

In the main integral of the companion proof the resulting normalized pointwise upper envelope replaces (cosh x−1)/x² by (cosh x−1)/x²−3/128. This envelope is positive; consequently one can still extend the upper ramp width to t r for any t>τ. After integration the support ratio is at most
```
(1/π) [Σ_(m≥1) (4t/C)^m/(m(2m)!) − 3t/(32 C)] + o(1).
```
At t=301/25 and C=37/4 the bracket is <781/250, by summing through m=5 and bounding the rest by twice term 6 (successive ratios after term 5 are <1/20). Since π>157/50 this is below 0.995. Use A=399/400, K=8192 as before, with strict digit slack for integer quotient rounding. All r marks and the endpoint are retained.

The next question is to optimize the joint sine sum itself, or pack several multiplicative frequencies into disjoint groups rather than using only pairs.
