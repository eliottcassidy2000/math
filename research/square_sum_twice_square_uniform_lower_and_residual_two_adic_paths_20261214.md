# A universal 25/16 lower coefficient at twice-square fixed centers

For every fixed positive integer s, the induced subdivided-star height at center C=2s² satisfies
```
H_C(r) ≥ (25/16)r² − O_s(r log(2r)).
```
This covers even s at **every** dyadic valuation, and places no condition on 3|s. The newer [sharp two-link ternary calculation](https://github.com/eliottcassidy2000/math/blob/cadc8eb612d2078c2f2bb9c075e409ffcb0c7d4b/research/square_sum_two_link_forest_exact_ternary_height_20261214.md) is stronger on its odd ternary family; here a single partner formula gives a different contraction that works uniformly across the remaining center types. For comparison, the [nonsquare-center localized-divisor matching](https://github.com/eliottcassidy2000/math/blob/6108e38a37bff85f539edf6358b401daa0981823/research/square_sum_nonsquare_center_balanced_matching_secondary_height_20261214.md) gives the stronger inverse-logarithmic secondary term there (beyond the split-prime small-power and logarithmic bounds), but does not decide its leading constant.

## One partner formula and the unused class

Take b(k)=4k−2s, representing the root class −2s mod 4, and a(k)=3k+s. The exact identity
```
a(k)²+b(k)²−4s² = (5k−s)²
```
gives a genuine port conflict. For fixed s, all but O_s(1) root pairs indexed by b(k)≤M are positive admissible roots, distinct from the center and from each other within each pair, with both roots at most M. The map a is injective. It lies outside the b-shore except when k≡3s mod 4. Thus we get three disjoint matches per four b-indices by using a on those three classes, without spending any leftover root.

Specify λ∈{0,1,2,3} by λ≡3s mod 4 and write the unused indices as k=4j+λ. At such an index a can itself be written as another b-root, namely b(k′) for k′=(3k+3s)/4. It belongs to the unused class just when k′≡λ mod 4; then its index within that class is
```
j′=(3j+c)/4,     c=(3s−λ)/4 .
```
Translate x=j−c. The residual conflict links are now exactly x→3x/4 on positive x divisible by 4. Removing the finitely many nonpositive or inadmissible indices costs O_s(1). The unused x-range is [1,N] up to O_s(1) endpoints, with N=M/16+O_s(1).

## The residual paths have exact matching density 1/5

For positive x mark it when floor(v₂(x)/2) is odd. Every mark has v₂(x)≥2, so it maps forward to a smaller positive unmarked x, and the forward map is injective. This constructs a matching with one edge per mark. Every edge changes floor(v₂(x)/2) by one, so the same marks form a vertex cover. Thus the matching is exact within this residual link graph. Its size is
```
Σ_(j≥0) #{x≤N : v₂(x)∈{4j+2,4j+3}} = N/5 + O(log(2N)).
```
The density is (1/8+1/16)/(1−1/16)=1/5. There are O(log N) nonempty valuation scales and each carries O(1) rounding error.

Combining the three-per-four primary matches and the residual matching gives (3/16+1/80)M−O_s(log(2M))=M/5−O_s(log(2M)) actual disjoint port conflicts. An independent port bank can therefore contain at most 4M/5+O_s(log(2M)) roots. The cutoff M=floor(√(H+C)) yields the claimed lower height. The proof makes no claim that this matching is optimal in the full physical graph.
