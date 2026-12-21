# Independent path endpoints give 1,739 depth-six Moore ties

Conditional on existence of a degree-57 Moore graph, **1739 positive ties at depth six** certify its farther endpoint. The 1730 unrestricted optimum remains nine away. This uses a sharper Hall estimate on the path endpoints, not more general expansion for arbitrary pivot sets.

## Pin bank

Use [the sixth and seventh moment bounds](./shannon-moore-seventh-moment-1754-ties.md) on a uniformly chosen untouched bank of ten branches. In the linked integer replay set b=10 and use q(x)=100x³+44x²−1451x−219 in the nonnegative filter (7−x)q(x)². The expected trace ratio at −8 is at most

    25465661219549659046400 / 27355587336075038040000 < 1.

Hence one ten-branch bank has zero −8 modes on its branch-zero space. By complementary dimensions, exactly 1672−550=1122 +7 modes can be supported on the other 47 branches. Choose 1122 identifying pin coordinates and delete the other leaves there. Retain all centers. The edge count of any tree on the retained labels is

    3249−47·56+1122 = 1739.

## A better Hall estimate for independent endpoints

Cover the graph induced on the pins by the fewest vertex-disjoint paths, allowing singleton paths. Pick one endpoint per path. These chosen endpoints form an independent set W: any edge between endpoints on two different paths would concatenate those paths and contradict minimality. Their count is at most 400 by the Hoffman bound, although the estimate below does not need that bound. Reserve one untouched shore and use the remaining nine as child locations U.

For a subset W of the selected independent endpoints of size w, let n=47·56=2632, f=w/n and x=1_W−f 1_T, supported on the selected shores T and centered globally. Let B be the adjacency block from T to U. Every vertex in T has 9 children available and every vertex in U has 47 neighbors in T. The vector B^T1_W therefore has mean 47f, with centered part B^T x. Its squared norm is the cross-edge incidence norm to which Hall's Cauchy bound applies.

On global zero-sum vectors the norm of A+(1/2)I is 15/2. Crucially, on the W coordinates its output on x is exactly 1/2−(47−1/2)f, since W is independent and the selected induced graph is 46-regular. The W coordinates and U coordinates are disjoint. Consequently
     
    ||B^T 1_W||² / w
       ≤ (9·47) f + (225/4)(1−f) − (1/2−(93/2) f)²
       = 56 + (1653/4) f − (8649/4) f²
       ≤ 56 + (1653/4)² / 8649
       < 81 = 9².

Cauchy–Schwarz gives |N_U(W)|≥(9w)²/||B^T 1_W||²≥w. Thus all path endpoints get distinct untouched children. The subtractive square is the improvement over ordinary Hall: it is energy already spent on the independent endpoint set and cannot also appear in the child register.

## Reparent paths and verify all cuts

For each path, attach its unchosen endpoint to that endpoint's original center; for a singleton use its own original center. Keep its path edges, remove the other pin-parent edges, and attach the matched untouched child at its chosen endpoint. Remove the child's old edge to its center. Together with the original root-to-center edges and unchanged unmatched leaf edges, this is a tree on exactly the original retained labels.

Use P the −8 projector and the earlier spectral cut test. If a downward cut s vanished on every flow, choose f=s modulo deleted coordinates with P f=0. Then (7I−A)f must be constant.
     
* A pin cut contains a suffix of one path and exactly one untouched child. Its root equation has value zero, whereas at the child's untouched original center the value is −1. This also handles unchanged or reparented untouched-leaf singleton cuts.
* A center-b cut represents −7e_b−e_o modulo the deleted span and the kernel of P, plus imported leaves or minus exported leaves. Its root equation is zero. If b is not the reserved center, test at the reserved center: it neither has support among the deleted leaves nor supplies a child, so the value is 1 from e_o. If b is the reserved center, its own branch was unchanged; test at any other untouched center to get 1.

Thus every edge cut has nonzero flow for a generic rational choice. The weighted mass-63 edge ties then certify the full +7 relation span at denominator 64, as in the [previous tree constructions](./gauss-moore-seven-branch-depth-six.md). This extends [the 44-branch path cover](./erdos-moore-path-cover-44-branches-1745-ties.md) by keeping the independent set's contribution in the spectral estimate.
