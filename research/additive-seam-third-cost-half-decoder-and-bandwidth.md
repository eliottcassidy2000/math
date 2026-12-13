# The third-cost seam has exact bandwidth 5q/16

Use the [third-cost classification](https://github.com/eliottcassidy2000/math/blob/1af52303d49a6197677ae9818b19c2d9c040ef3e/research/additive_seam_third_cost_one_row_annihilator_20261213.md) for q=2^d>=65,536. An optimal mask has eight cosets of a common subspace K as its bad cliques. A third-cost mask changes a unique vertex x by a nonzero covector beta vanishing on K. Its exact graph bandwidth is **5q/16**. Its full named affine-half cost list also decodes the mask, by a different signature from the [second-cost half decoder](https://github.com/eliottcassidy2000/math/blob/e286433f0b07f62f9740b24f6a428e04b3d2f46b/research/additive-seam-all-rank-second-mask-single-row-rigidity.md).

## Graph structure and exact bandwidth

Put s=q/8. Because beta vanishes on K, it is constant on each of the eight quotient fibers. The edit leaves x adjacent to all s−1 other points in its home clique and adds all vertices in exactly four other cliques as neighbors. No other pair changes. Thus the graph consists of three isolated K_s components and a component with a universal center x and five disjoint cliques after removing it (four of size s, one of size s−1).

Any layout must fit all 5s−1 neighbors within one distance b on either side of x, hence b>=ceil((5s−1)/2)=5s/2. To attain it, place two full cliques on each side of x. Split the short clique into s/2 and s/2−1 points, directly adjacent to x on the left and right. Leave the two full cliques on each side contiguous. The farthest endpoints from x are 5s/2 and 5s/2−1 away, while the split clique spans only s−1 index steps. Append each isolated clique as its own contiguous block. This attains b=5q/16. For comparison the optimal masks have bandwidth q/8−1 when arbitrary orderings are allowed. This bandwidth theorem is not specific to the A203069 ordering.

## A named-half decoder

Set a=q/16, and let C be the minimum cost for a q/2-row half. For a nonzero normal lambda, the two half costs, with the edited-vertex side listed second, are
```
condition                       normals    half costs
lambda outside K^perp              q−8      C, C+4a
lambda = beta                       1       C+4a², C+4a²
lambda in K^perp except beta        6       C+4a², C+4a²+4a
```
In the first case every old fiber splits, so the unedited half was optimal. In the other two cases each half initially contains four whole fibers, increasing its cost by 4a². The edit is transverse precisely at lambda=beta. For any other lambda it changes 4a internal comparisons, all from good to bad.

The seven normals with neither half optimal recover K^perp. Among those, exactly one opposite pair has equal half costs; its normal is beta. For each other normal, the more expensive side contains x. These normals span the dual space (there are q−2 of them), so x is determined. In particular the third level has q−8 optimal affine halves, and the only equal-cost opposite pair is nonoptimal, as opposed to the equal optimal pair at the second cost.
