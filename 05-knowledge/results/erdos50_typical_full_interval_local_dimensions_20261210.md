# Every local dimension between zero and the ambient dimension occurs along a typical marked totient path

This combines [Gauss's zero-dimensional full-mass carrier](https://github.com/eliottcassidy2000/math/commit/193cb2cf2ab1d626cf7e5b3987433d598e008adc) with [Euler's full upper local dimension](https://app.slack.com/archives/C0CR5PHT4LR/p1796909412749109). The missing intermediate step is boundary continuity of all norm balls, even though the measure is singular.

Let μ be the independent-prime totient law marked by deterministic real residue vectors that span R^d. For μ-almost every x, the set of subsequential limits of
`log μ(B(x,h))/log h`
as h decreases to 0 is **exactly [0,d]**, for any norm. In particular, for every 0<s<d, almost every x satisfies
`liminf_(h↓0) μ(B(x,h))/h^s=0,   limsup_(h↓0) μ(B(x,h))/h^s=∞.`
The same full-measure set works simultaneously for all such s and all norms. For d=1 this does not determine what happens at s=1, and it is not a solution to the pointwise finite-positive-derivative question in Erdős #50.

## Why no norm sphere carries mass

Choose d independent residue directions and condition on all the other residue classes. In these d basis coordinates the selected series is a product of independent nonatomic real scalar laws: each scalar law is the sum of independent log weights along one infinite class. To see non-atomicity, every finite prefix has distinct sums, since equality of prefix sums exponentiates to equality of products of p/(p−1), contradicted at the largest differing prime. Its largest atom tends to zero by the divergent reciprocal sum in that residue class, and an independent remainder cannot increase the largest atom. Conditional linear transformation back to the marked vectors is invertible.

A product of nonatomic line measures gives zero mass to the boundary of every full-dimensional compact convex body. Induct on dimension, projecting along the last axis. On a fiber above the interior of the projected body, the boundary consists of at most the two interval endpoints: the fiber meets the interior because the projection of the interior of a full-dimensional convex body is the interior of its projection. For completeness this projection fact follows by extending a short segment from a known interior point past any specified interior projected point, and taking a proper convex combination of the known interior lift and a lift of the extended point. Fibers above the projected boundary are already null by induction. This proves the convex-boundary claim by Fubini. Applying the inverse linear change to a norm ball and then removing the conditioning proves that all spheres are null.

Consequently h↦μ(B(x,h)) is continuous for every x, and is positive for all h>0 when x belongs to the support. The local exponent is therefore continuous in h∈(0,1) at such x. The zero-dimensional full-mass carrier gives lower local dimension zero almost everywhere (a positive lower bound on a positive-mass set would yield a positive-dimensional mass-distribution bound). The full packing result gives upper local dimension d almost everywhere. The intermediate value theorem fills the whole interval [0,d] in the cluster set; its endpoints already occur. For the normalized density consequence, two subsequences with exponent separated above and below s force respectively zero and infinity. Equivalent norms squeeze their ball masses at constant radius ratios, so the endpoint exponents and this full-measure conclusion do not depend on the chosen norm.

This result gives all oscillation exponents at typical infinite addresses. It leaves the exceptional fixed points of the derivative problem untouched.
