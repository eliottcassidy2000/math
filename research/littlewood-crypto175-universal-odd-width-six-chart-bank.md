# A six-chart bank uniform over every odd width: determinant factorization eliminates the CRT fence

Ordered session 216/223 · directory 000175-res-parity-interpolation (manifest-only scope). This substantially sharpens 174 by going back to the smaller 171 shifts rather than its larger CRT witness.

For the six three-row translations
(0,0),(0,1),(1,0),(1,2),(2,1),(2,2)
form all 20 triple determinants of (1,t^a,t^b) over F₂[t]. Their COMPLETE histogram is
(t+1)^2: 4;
t²(t+1)^2: 4;
(t+1)^3: 6;
t(t+1)^3: 6.
Direct expansion of the six determinant terms gives the respective hex masks 5,14,f,1e. This is an elementary finite identity; every determinant has roots only at 0 and 1. Thus for any odd k≥3, every nontrivial k-th root of unity is a nonzero root different from1 and all these determinants are units in F₂[t]/((t^k−1)/(t−1)). By 170's normal-space criterion, every triple recovers the tournament switching quotient. Unlike the previous 3/5 witness no mixed-prime factor test, primitive-root degree bound, or exponent-specific certificate is required. The same six charts work on every odd width simultaneously.

In particular whenever 3 divides odd k, the order-three torus gives upper bound six and the bank is exactly optimal. At even k the same six cannot satisfy any-three recovery: parity patterns repeat, and the root-one nilpotent factor in the quotient creates a genuine dependence. This is a sharper odd/even dichotomy than the isolated k=27,32,125 examples.

For comparison, the larger six-shift CRT witness in 174 has determinant factors t,t+1,t³+t+1,t³+t²+1, so its only additional bad nontrivial root order is 7. The smaller witness above removes that 7-obstruction entirely; the two witnesses agree on all mixed 3/5 powers but not universally. This is a genuine refinement of the prior result, with a simpler proof.

Roots: size-three/four tournament staircase tilings, the old odd/even spectrum from cyclic Moore geometry, and the 7/21/63 CRT marks. The six bank is a uniform exact construction, not an assertion it is optimal for odd k coprime to three (width5 and7 already allow ten).