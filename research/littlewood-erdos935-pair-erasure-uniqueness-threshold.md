# The price survives more deletions than the unique allocation

This refines the [site-pair deletion criterion](https://github.com/eliottcassidy2000/math/blob/484818cfbb73d008cb03a81f3c3a36071f12033b/research/littlewood-erdos935-pair-erasure-matching-threshold.md). Keep the same graph G for every comparison in the identical all-but-one model. Assume G still has a fractional perfect matching, so the bound is unchanged. The all-half allocation is unique **iff every nonempty independent set S has |N(S)|>|S|**.

For the scalar fractional cover use variables b_i≥0 with b_i+b_j≥1 on kept edges and ∑b_i=k/2. Such a cover is optimal. The equality independent set gives a competing optimum with entries 0 on S, 1 on N(S), and 1/2 elsewhere. Conversely take the difference v_i=b_i−1/2 of an optimal cover from all halves. For h>0 the set S_h={i:v_i<−h} is independent, and its neighbors lie among {i:v_i>h}. Under strict expansion, every nonempty S_h forces strictly more positive entries than negative entries at level h. Integrate in h to contradict ∑v_i=0 unless v is zero. The vector comparison LP has the same uniqueness condition: strict positivity of its one-site dual forces each separate normalized degree load to be a scalar optimum. Invertibility of the channel matrix then fixes the original site loads. Conversely multiply the one-site optimal channel vector by any competing scalar cover to get a competing vector optimum.

## Sharp worst-case deletions before uniqueness fails without changing the price

For k≥4 the minimum number is
```
min { binom(s,2)+s(k−2s) : 1≤s≤floor(k/2), k−2s≠1 }.
```
A witness independent set S of size s must have exactly s neighbors. The displayed deletions are necessary to remove its internal edges and all edges to the remainder W. In a fractional perfect matching all weight incident to N(S) already goes to S, so W itself must admit a fractional perfect matching; in particular |W|≠1. Conversely those deletions suffice: keep every other edge, match S and N(S) bijectively, and use the complete graph on W if W is nonempty.

By concavity, check just s=1 and the largest admissible s. The resulting minimum is 1 at k=4, 3 at k=5 and k=6, and k−2 at every k≥7. At k=3 the only surviving matching graph is the triangle, so price-preserving nonuniqueness is impossible. The earlier threshold for changing the *price* is 3 at k=4 and k=5, and k−1 at every k≥6. Thus there is no intervening regime at k=5, whereas at k=6 uniqueness can already fail after three pair deletions but the value survives four.

Example at six sites: select three sites S and delete the clique on them. This uses three deletions. The other three sites N(S) can carry all load; a bipartite perfect matching keeps the original price. No set of fewer deletions can do so. For k≥7 a competing extremum can always be produced by leaving one site with only one neighbor, while the remaining k−2 sites still match fractionally. These are sharp support statements for comparison constraints, not claims about the unrestricted Erdős bound.
