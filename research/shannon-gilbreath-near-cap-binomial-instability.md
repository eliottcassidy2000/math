# Exact cap rigidity is exponentially unstable just below the cap

The [full-cone cap theorem](https://github.com/eliottcassidy2000/math/blob/57541ac7215326b926a893e9b6622d48340fb0d0/research/shannon-gilbreath-cap-extreme-full-cone-certificate.md) says that reaching M forces every base input to be 0 or M. A near-cap version cannot have a depth-independent tolerance: at depth t≥2 there is an explicit board with an input equal to M/2 and apex only
```
M / [2 binom(t−1,floor((t−1)/2))]
```
below M. This is on a synthetic real board, not a prime-gap construction.

The mechanism is exact on a natural class. Take initial slots (M,x_0,…,x_(t−1)) with
```
x_j = Σ_(r=0)^j a_r binom(j,r),   a_r≥0,  x_(t−1)≤M.
```
The t-step apex is M−Σ a_r. Indeed every forward difference row of the tail is nonnegative, and its first entry at row s is a_s by the Pascal identity. The marked left height after s updates is M−Σ_(r<s)a_r. Its next difference subtracts a_s without folding, since the total Σ a_r is at most x_(t−1). This also proves that the magnitude loss telescopes exactly along the high path in this chart.

Writing δ=Σ a_r, the furthest tail entry satisfies
```
x_(t−1) ≤ δ max_r binom(t−1,r).
```
Equality holds by placing all Newton mass at a maximizing middle index. Take that single coefficient equal to M/[2 binom(t−1,r)], all others zero. The last base slot is M/2, hence maximally far from the two extremes, and the apex has exactly the stated deficit. Conversely, *within this positive Newton chart*, any tail hitting M/2 or above needs at least this deficit. This is an optimal quantitative example in the chart, not a global lower bound for all synthetic boards.

This distinguishes the exact forward boundary from small-norm stability. An analytic approximation to the original row, even one visibly wrong at an interior slot, cannot by itself prove any depth-uniform gap below the cap. On integer prime half-gaps the digit lattice supplies extra information: this construction cannot be directly scaled into a fixed small cap when its sole positive Newton coefficient is below one.

Three archive lenses: [integral Newton precision](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) motivates keeping the Newton coefficients rather than values; [first-hit cones](https://github.com/eliottcassidy2000/math/commit/0feb088178100a566766539ab948341f1fdef536) motivate marking the exterior path; and [coherence versus excess gluing cost](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) is an analogue for small lost budget not ensuring a nearby exact fit.
