# Moore positive ties: short local cycles rather than doubled basis ties

This improves the [depth-seven positive tie budget](./euler-moore-bounded-depth-positive-ties.md) at the farther-neighbor endpoint while preserving depth seven. It also gives a nearer-endpoint tradeoff at depth eight. Existence of the degree-57 graph is conditional throughout.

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
