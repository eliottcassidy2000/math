# The best macroscopic square-sum cut has supremum one half

For the [limiting radial edge measure](https://github.com/eliottcassidy2000/math/blob/f816b761b24f883ce7f22115459dfe0af245911a/research/square_sum_actual_conflict_radial_density_all_tangents_20261214.md) at a fixed odd center, suppress the positive prefactor and put K(x,y)=1/sqrt(x²+y²) on (0,1]². A macroscopic two-coloring is a fixed measurable sign s(x)∈{−1,+1}, applied to root position x/M. Its **continuum** cut fraction has supremum 1/2, never attained by a sign. Finite interval colorings approach it, and a mask with at most N intervals can achieve a deficit O(exp(−c sqrt(N))). The earlier [single-threshold optimum](https://github.com/eliottcassidy2000/math/blob/8e6bc207e52af37a3ca4e6cdb4019cf2220f9806/research/square_sum_radial_rectangular_conflict_cut_20261214.md) was about 39.3%.

This is not an upper bound for unrestricted cuts on the integer graph. The radial limit can transfer each fixed interval mask as M→∞, but it does not uniformly see colorings depending on M or on the arithmetic identities of individual roots. In particular the [density-one independent bank for nonsquare centers](https://github.com/eliottcassidy2000/math/blob/8ae8167166ef4a4171f7dc13e327c6394b207211/research/square_sum_fixed_nonsquare_centers_sharp_coefficient_one_20261214.md) makes it especially important not to conflate root mass and edge mass.

## 1. Why no single macroscopic sign reaches half

Write T=∫∫K=2 asinh(1). The cut fraction is 1/2−E(s)/(2T), where
```
E(s) = ∫∫ s(x)s(y) K(x,y) dx dy
     = (1/sqrt(π)) ∫₀^∞ t^(−1/2) |∫₀¹ s(x)e^(−t x²) dx|² dt.
```
This is the Laplace representation of the reciprocal square root. Absolute integrability for |s|≤1 follows from K∈L¹. If E vanishes, the inner transform vanishes for every t>0 by continuity, then all ∫s(x)x^(2j)dx vanish by differentiating at zero. Since polynomials in x² are dense in C[0,1], s=0 almost everywhere. Hence no measurable sign attains half. The assertion that the integer graph realizes the continuum fraction is only needed here for finite interval masks (or more generally masks with null boundary), where it follows from weak convergence of the edge measure.

In fact among measurable signs E(s_n)→0 exactly when s_n tends weak-* to 0 in L∞. To prove this, approximate K in L¹ by finite sums of products of indicator functions of rectangles. The corresponding bilinear forms are continuous along bounded weak-* sequences. Conversely take a subsequential weak-* limit on the unit ball (sequentially compact since L¹ is separable); vanishing energy forces this limit to be 0. Thus approaching one half requires the colors to mix evenly against every fixed integrable test on root position.

## 2. A graded moment mask reaches half quickly

This transfers the [older Prouhet archive mechanism](https://github.com/eliottcassidy2000/math/blob/7f431ca537bf32608f7dfb652e75f5a6c4f75f77/research/twin-displacement-camouflage-growing-prouhet-orders.md): hide a sign from low-order moments, then ask how many moments the observer actually resolves. Here the Gaussian features depend both on the moment order and the distance to the singular corner, so a geometric grid replaces equal-length blocks.

There is a k+1-piece sign on any interval whose first k polynomial moments (degrees 0 through k−1) vanish. On [−1,1], put x=cos θ and use sign(sin((k+1)θ)). The functions cos^j(θ)sin θ for j≤k−1 are linear combinations of sine modes 1 through k. The chosen sign has only sine modes at odd multiples of k+1, so all these integrals vanish. Affine rescaling gives the construction on any interval.

Divide [a,1] into J adjacent intervals of multiplicative ratio 9/8, with a=(8/9)^J. On every interval use this k+1-piece sign, and assign any one sign on [0,a]. On a cell [b,9b/8] Taylor-expand the Gaussian feature e^(−t x²) at b to degree k−1. On the complex circle |z−b|=b/4, Re(z²)≥b²/2, hence Cauchy's coefficient estimate and the half-radius remainder give error at most 2·2^(−k)e^(−t b²/2). The polynomial contribution vanishes. Summing over all cells, the outer transform is bounded by C·2^(−k) min(1,t^(−1/2)): replace each weighted cell length by the integral of a comparison Gaussian, using x≤9b/8. Its energy contribution is O(4^(−k)), since t^(−1/2)min(1,t^(−1/2))² is integrable. The inner interval transform is bounded by min(a,Ct^(−1/2)); its energy is O(a), by splitting at t=a^(−2). The square of the sum is at most twice the sum of squares, so
```
E(s) ≪ (8/9)^J + 4^(−k).
```
Take J and k both of order sqrt(N), with J(k+1)+1≤N. This proves the stated stretched-exponential deficit for interval masks. It is an achievable rate; no matching lower bound in N is claimed.

**Dictionary:** the [integral null-frame card](https://github.com/eliottcassidy2000/abstract-structures/blob/525b1a6e5a6038175d0f874180572ccc31a0a137/abstract-concepts/integral-null-frame-shared-layer-spectrum.md) separates a local arithmetic spectrum from a physical window. In the cut problem the measure already integrates out that arithmetic; the remaining smoothed observer is a strictly positive Laplace-feature Gram form. Moment cancellation approaches its relaxed optimum but cannot attain it with a deterministic macroscopic sign.
