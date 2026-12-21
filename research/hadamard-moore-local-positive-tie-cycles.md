# Moore positive ties: short local cycles rather than doubled basis ties

**Both degree-57 endpoints attain their exact minimum positive tie count at depth seven: 1521 nearer, 1730 farther.** The mechanism is a cycle of midpoint comparisons whose subjects and address corrections move together. The initial local-cycle construction is included as a stepping stone. Existence of the degree-57 graph is conditional throughout.

## A cycle of midpoints needs one tie per edge

Fix a subject P and a cyclic list of addresses X_1,...,X_m with the same image in the target drawing, different from P. Put M_i=(X_i+X_{i+1})/2, cyclically, and prescribe the tie from P to X_i and M_i. These are positive distances in the target drawing. In any compatible drawing the identity

    ||P-X_i||² - ||P-M_i||²
       = (||P-X_i||² - ||P-X_{i+1}||²)/2 + ||X_i-X_{i+1}||²/4

implies all successive differences vanish: sum the ties, and the first term telescopes. Thus m points whose m−1 differences are independent need m positive ties, with no shared interior cushion across other cycles. For m=2 the two orientations are the two midpoint ties; for m>2 the overhead is still one.

## Farther: 1787 positive ties at depth seven

Write A for adjacency and e_u for a vertex label. At the farther-neighbor endpoint the relation space is E_+=ker(A−7I), of dimension 1729. The columns F_u=(A+8I)e_u have equal images for every u, because their differences are in E_+. Their nonnegative integral mass is 65. Fix a root o, and cover the labels by closed neighborhoods N[w] for w in N[o]. There are 58 such charts, each containing o, and the cover is complete by diameter two.

In the w-chart subtract just e_w from every F_u, u in N[w]. Every F_u in that chart has coefficient at least one on w. Therefore X_u=(F_u−e_w)/64 is a legal depth-six dyadic list in this chart. Its difference from X_o is exactly (F_u−F_o)/64. Its support still has at least 57 labels. Across all charts the differences F_u−F_o span E_+, so choose a global basis from them, assigning each basis vector to a chart that contains its u. In every nonempty chart take the cyclic construction on X_o together with the assigned X_u. The target chart has a common image for these lists. Choose P as an original point with different image (available since the original labels are distinct). Participation holds: each X_i and midpoint has at least three support labels, and P,X_i,M_i are distinct as lists, so they have distinct representatives. M_i has depth seven.

The total is 1729 plus the number of nonempty charts, at most 1729+58=1787, as compared with 3458 for two ties per basis relation. The strict positive reference can also be certified using comparison with the midpoint of P and X_o, still at depth seven, if needed. No optimality at depth seven is asserted. This bound requires only the Moore diameter, spectrum, and exact adjacency.

## Nearer: 1672 positive ties at depth eight

At this endpoint E_-=ker(A+8I), of dimension 1520. Now F_u=(A−7I)e_u has signed mass with total 50. Select a basis of differences F_u−F_o and split the 1520 nonroot labels into 152 blocks of ten. For each block let V be its ten labels plus o. Set C=7 sum_{v in V}e_v + e_o. Then F_u+C is nonnegative of total 128 for every u in V: the sole negative entry −7 at u is canceled and the total is 50+77+1. Thus X_u=(F_u+C)/128 has depth seven. Use one local cycle per block, bringing the total to 152 blocks × 11 ties = 1672 ties at midpoint depth eight. This is a separate point in the depth-versus-tie tradeoff, not a claim at depth seven for the nearer endpoint.

In both cases the PSD identity applies in every compatible realization and forces the full original affine kernel, and the original endpoint drawing shows the certified rank ceiling is attained.

## Farther sharp: 1730 positive ties at depth seven

The missing ingredient is that the subtraction e_w can vary with a comparison, if *the subject uses the same subtraction*. Let H be any set of at most 64 chart centers, and choose an integral vector T of mass 65 with coefficient at least one at each chart center. For any u,v in the same N[q] for q in H, make legal depth-six lists

    P_q=(T−e_q)/64,  X_{u,q}=(F_u−e_q)/64,  X_{v,q}=(F_v−e_q)/64.

The displacements X_{u,q}−P_q=(F_u−T)/64 are independent of q, as formal vectors. Thus the single midpoint tie for each edge of a cycle of vertices still telescopes over *varying charts and subjects*. Choose T to be sum_{q in H}e_q plus 65−|H| copies of some label. Since at least one extra copy remains, and labels have distinct images, one can choose that label so T has image different from the common image of the F_u. The reference distances are then all positive. Participation follows as in the local construction: both the compared address and midpoint have large support, and P_q differs in image from them.

It remains to build a cycle of an affine basis for the F_u with edges lying inside the charts of at most 64 centers. Fix o, choose w adjacent to o, and choose distinct z,z' adjacent to w other than o. Use as centers the 57 neighbors of o together with z,z', a total of 59. The 57 branches are the sets B_b=N[b] minus o, indexed by the neighbors b of o. They partition all labels other than o: the graph is triangle-free and each nonadjacent pair shares exactly one neighbor.

For every b≠w, choose the unique common neighbors x_b of z and b, and y_b of z' and b. They exist since z,z' lie in branch w, hence are nonadjacent to b. They lie in B_b. They are distinct since z,z' already share their unique common neighbor w. Call x_b and y_b the two portals of branch b. All x-portals are pairwise nonadjacent, as they share z. All y-portals are likewise independent. Cross edges form a matching: if an x-portal were adjacent to two y-portals there would be a 4-cycle through z'. Likewise at a y-portal. Neither o nor w is adjacent to any portal in the other branches. On the set consisting of the portals and o,w, the induced adjacency has maximum degree one, including the edge ow.

These compulsory vertices have **affinely independent F-images**. For a real zero-sum coefficient vector h supported there, h^T(A+8I)h≥7||h||², by the preceding induced matching. So a nonzero h cannot map to zero under A+8I. (This independence is in the affine *register* of F-vectors, not in their images in the endpoint drawing, where they all coincide.) Extend the compulsory points to an affine basis of 1730 F-vectors by choosing additional vertices. The basis then contains both portals in every branch b≠w.

Traverse the 56 other branches in any order, from an entry portal to an exit portal, going through all the selected vertices in each branch. Consecutive vertices within a branch share its b-chart, no matter their actual adjacency. Use opposite portal types at entry and exit, alternating the entry type with the branch number; then each branch exit and the next entry have equal types and share z or z'. Start at o with an edge to the first entry, using that branch center. The last exit can go to w since w belongs to both portal charts. Traverse the selected vertices in branch w starting from w, then return to o, using the w-chart. This cycle visits each basis vertex exactly once.

Use the variable-subject midpoint ties above. Their sum forces the squared lengths of all F_u−F_v on the cycle to vanish. These differences span E_+ because the F_u were chosen as an affine basis. Thus exactly 1730 positive ties at depth seven suffice. This equals the [unrestricted positive tie lower bound](./euler-space-from-reason-positive-ties-sharp.md). The depth of this simultaneous certificate is an upper bound, not a lower bound ruling out depth six. No Moore graph existence claim is involved.

## Nearer sharp: 1521 positive ties at depth seven

For this endpoint we can use *every* pair without restricted charts, by adding instead of subtracting. Let F_u=(A−7I)e_u as above, signed total 50, and choose T nonnegative integral of mass 50 with image distinct from the common image of F_u. One can take 50 copies of one of the original labels. For each edge u→v of a cyclic ordering of an affine basis of 1521 F-vectors put C_{uv}=7(e_u+e_v). Form

    P_{uv}=(T+C_{uv})/64,
    X_{u,uv}=(F_u+C_{uv})/64,   X_{v,uv}=(F_v+C_{uv})/64.

The cushion cancels the negative entry at each compared vertex. All three lists are nonnegative of mass one, depth six. Subtracting the subject eliminates C_{uv} and gives the common displacement (F_u−T)/64. Compare X_{u,uv} with the midpoint of the two X's from P_{uv}; these ties are positive at the target. The summed identity now forces every difference on the cycle to vanish. The support and participation proof is the same as on the farther side. Therefore 1521 ties at depth seven attain the unrestricted positive-tie lower bound here too.

For either endpoint, midpoint depth is at most seven; it is not asserted that six is impossible. If strict positivity in every compatible drawing is desired rather than positivity in the given drawing, add one strict comparison between the common reference displacement and its halved version at any one edge. The shared displacement identity and forced zero cycle differences then protect all of the reference lengths without increasing depth.
