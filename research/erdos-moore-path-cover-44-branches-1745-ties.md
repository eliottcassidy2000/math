# Path-cover reparenting gives 1,745 depth-six ties

Conditional on a degree-57 Moore graph, **1,745 positive comparisons suffice at depth six**, 15 short of the 1,730 target. This implements Hadamard's path-cover idea: reparent chains of pins rather than assigning an exterior leaf to each pin. A whole outside branch remains unused.

## A 44-branch bank with at most 960 pins

Use a 13-branch complementary bank. In [Cauchy's seventh-moment replay](https://github.com/eliottcassidy2000/math/blob/32bb54227ba14a21932de0348fb4683caba0079c/research/cauchy-moore-seventh-moment-1754-depth-six-ties.md), replace b=16 by b=13, and use the nonnegative test (7−x)q(x)² with q(x)=3809+18300x−612x²−1000x³. The trace upper bound divided by the test at −8 is
    7231371222020086873892160 / 2179826669709453294129600 < 4 .
These are the same degree-six upper and degree-seven lower moment inequalities, as the degree-six coefficient of the unsquared test is 7·1000²−2·612·1000>0 and the degree-seven coefficient is negative. Thus some 13-branch complement has at most three −8 residual modes. The [complementary-shore dimension formula](https://github.com/eliottcassidy2000/math/blob/109b795d22f81a49fbc4a6cda9515a2bccf11cbc/research/nemenyi-moore-five-shore-pentagon-moment-1789-ties.md) gives at most 1672−13·55+3=960 +7 modes supported on the 44-branch bank. Choose coordinate pivots for this supported kernel and delete every other bank leaf.

## Match one child per path

Cover the pivot-induced graph by the smallest possible number of vertex-disjoint paths, allowing singletons. Endpoints of different paths are nonadjacent, since otherwise the two paths could be concatenated. Pick one terminal endpoint from each path. These selected endpoints form an independent set, so there are at most 400 by the ambient Hoffman bound 3250·8/(57+8)=400.

Reserve one of the 13 outside branches; the other 12 supply children. For any endpoint set of size w, [the centered matching estimate](https://github.com/eliottcassidy2000/math/blob/b60a6e37fc9e1014f86e1c052f6be4d2984892ea/research/nemenyi-moore-39-shore-spectral-matching-1826-ties.md) bounds its external neighborhood below by
    144w / (225/4 + (44·12−225/4)w/2464).
The denominator is less than 144 even at w=400. Thus Hall matches all chosen endpoints to distinct children, without using the reserve branch. Keep the opposite endpoint of each path attached to its original center, reparent the other pins along that path, and move each matched exterior leaf under the chosen terminal endpoint. A singleton pin just gains its matched child. This remains a tree on the same retained vertices.

## All cuts carry flow

Write P for the −8 projector and K=15P=7I−A+J/65. A downward cut could force zero flow only if its indicator plus a vector supported on deleted leaves were killed by P. The deleted-label block is injective by the choice of pivots, so the retained tree edges still span the +7 kernel after projection.

* Every leaf or internal pin cut consists of a tail of selected pins and exactly one exterior leaf, or just an exterior leaf. A candidate lift y supported on leaves would have sum zero by the root row. The center of the exterior leaf then has (Ky)-entry −1, since none of its remaining leaves occur in y. So this cut is nonzero.
* A center cut has one center in its support and therefore a candidate lift y would have sum 65 by its root row. For any center other than the reserve, the reserved center sees neither the selected paths nor their exterior children, so its Ky-entry is instead +1. For the reserve-center cut use any other exterior center: the reserve gained and lost no leaves.

All cut flows are therefore simultaneously nonzero for a generic rational −8 eigenvector supported on the retained labels. Orient the tree edges by the flow; use its absolute values in Euler's common-displacement sum of squares. Each projected edge relation has positive and negative mass 63, so the shared displacement still fits denominator 64. The resulting tree has at most 3249−44·56+960=1745 edges, giving the asserted comparison count.

This settles neither the 1,730 target nor the existence of the graph.
