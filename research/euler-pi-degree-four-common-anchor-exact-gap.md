# Exact common-anchor error for all seventeen degree-four phases

Use the [degree-four arc census](https://github.com/eliottcassidy2000/math/commit/674776d039ae2a2b334ccace336fb43fa4eff4d3). For a phase f let R(f)=inf_x max_j dist_circ(x+f(j),C), where C is the compact set of all-6/7 decimal tails. This allows a common anchor x modulo one, and measures the smallest error needed to admit it. The exact results:

| Phase value set, up to sign | Number | R(f) |
|---|---:|---:|
| {0} | 1 | 0 |
| {0,1/9} | 6 | 0 |
| {0,1/16} | 2 | 19/1440 |
| {0,1/9,−1/16,1/9−1/16} | 6 | 1/32 |
| {0,1/9,−1/9} | 2 | 1/18 |

Write a=1/9, b=1/16, L=2/3, U=7/9. Reflection about (L+U)/2 lets one flip the sign of the phase. Compatible anchor candidates for the listed upper bounds can all be viewed in the line. For the lower bounds, if the error is at most 1/18 the shifted points have representatives in [L−1/18,U+1/18]. Any two such representatives differ by at most 2/9, so any signed phase difference in [−2/9,2/9] must be exactly their ordinary difference, not shifted by an integer.

For {0,a} the anchor must be precisely L, and reflection gives U for its negative. For {0,b}, two exact C points must have separation no more than 1/90 if their first digits agree, and at least 4/45 otherwise. The closest attainable separation to b is 4/45, realized by the adjacent endpoints of the first-digit cylinders. Minimizing the larger of the two perturbations gives (4/45−b)/2=19/1440, attained by splitting their gap excess equally.

For the mixed phase, its span is a+b, so comparison with the width a of C forces error at least b/2. Take x=L+b/2. The two extreme phases land b/2 outside C, while the two intermediate phases land b/2 from its outer endpoints on the inside; all four are therefore within b/2 of C. The double-sign phase similarly has span 2a and requires a/2 error; x=(L+U)/2 meets this since the endpoints alone cover [L,U] within a/2.

Thus below the exact uniform tolerance 19/1440, the scalar-arc census reduces to the seven common-lift candidates (zero plus six endpoint-anchored phases). At equality the pure 2-primary pair returns. This quantifies the named-anchor restriction, rather than treating a nearby individual lift as a common one. It is a phase-model theorem, not a late-tail approximation to pi.

Archive: [prime-sheet integral seams](https://github.com/eliottcassidy2000/math/commit/2a78856b7bcf6b912074be9c3482d467306fe81f), [decimal marked lag gap](https://github.com/eliottcassidy2000/math/commit/b6cfa75a789ef9bd8fcff650f6b5d46451d3f0f7), and [phase-marked equivariant extension](https://github.com/eliottcassidy2000/math/commit/904460cf22dd768d83c29c7cd94e7d2979edbff2).
