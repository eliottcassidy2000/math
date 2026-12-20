# The five-seam exceptions have exact weight enumerators

For five normalized transverse binary four-spaces, the pinned Boolean degree-four patch space has three cases. Here z marks the number of edited points, not the number of seams.

| Patch dimension | Weight enumerator |
|---:|---|
| 4 | 1 + 10 z^30 + 5 z^60 |
| 5 | 1 + 5 z^24 + 10 z^30 + 10 z^42 + 6 z^60 |
| 8 | 1 + 25 z^24 + 20 z^30 + 100 z^36 + 100 z^42 + 10 z^60 |

This strengthens [the dimension census](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c44b6385ee6a737b8c5bf552077a9c811c6daee4/research/nemenyi-project11-five-binary-seams-dimension-four-census.md) using [the common-plane classification](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d0d03d9248b763ca14354cb4db6a910472d08f90/research/gauss-project11-five-binary-seams-f16-common-plane-exception.md). These are support weights of finite patches, not an integral gluing result.

In the rigid case a patch shifts an even number of whole punctured seams, each with 15 points. In dimension five there is exactly one common plane U. Off the origin its U×U indicator marks three points on each seam. To pin the origin after choosing this marker, one must complement an odd number r of whole punctured seams. The resulting weight is 15+9r for r=1,3,5, giving 5,10,1 new patches at weights 24,42,60.

In the dimension-eight field case the five common planes partition the nonzero four-vectors. Their rectangles share only zero. If j common planes are selected, each punctured seam has 3j marked points before the whole-seam complements, and the pin enforces r≡j mod 2. Thus the weight is 15j+(15−6j)r. Complementing both selected plane and seam sets leaves the patch unchanged, the one relation among these generators. Taking j=0,1,2 gives each patch exactly once, with multiplicities binomial(5,j)binomial(5,r). Adding yields the stated enumerator.

A weight-24 patch uniquely recovers its hidden plane and its one complemented seam: its five support sizes are 12,3,3,3,3. Use the support on any of the small seams (or its three omitted points on the large seam), pull back along the chart, and adjoin zero. Consequently the weight-24 words distinguish one common plane from five without solving the rank problem. The dimension-five witness (0x5842,0x326d) and the field witness (0xc832,0xc832 XOR 0x8421) give both enumerators directly by eliminating the 93 lower-degree test rows and summing the weights of the kernel.
