# Simultaneous arbitrary-alphabet lift kernel; a degree-profile collision at 492 versus 510

Euler's simultaneous binary extension (seminar 1798033567.139149) and the [single arbitrary-coordinate lift theorem](https://github.com/eliottcassidy2000/math/commit/2b180a2ec94308228e33f5ddf40d3894fe2395cf) have one common all-alphabet generalization.

Fix a sharp base named-alphabet family with canonical block graph H, block set B and block arities t_v. Add d new named alphabets q_i with r_i=q_i−1. Allocate a nonnegative integer array a_{iv} with sum_v a_{iv}=r_i, and set s_v=1+sum_i a_{iv}. Put

 W(a_1,...,a_d)=N(a_1+1,...,a_d+1)/prod_i (a_i+1)!,

where N is the exact unweighted sharp family count (for all a=0 put W=1). Then the all-at-once lift count is

 (prod_i q_i!) SUM_a [prod_v W(a_{iv}:i) s_v^{t_v}] prod_{B} (1+sum_{v in B}(s_v−1))^{|B|−2}.

Equivalently W=s^{d−2} prod_i (s−a_i)^{a_i−1}/a_i!, with singleton coordinates canceling. All sums finite. This handles heterogeneous new and old alphabets simultaneously.

Proof. In the canonical colored block graph of the extension, choose internal spanning trees of each block. Contract all edges of new colors. This gives a spanning tree on the projected words because projected words are exactly the components of the new-only subgraph (when all old colors agree, their unique path uses no old color, since each color's component quotient is a tree). Each fiber v is a sharp local colored block tree using only new colors, with a_{iv} the total excess of its i blocks. For a fixed allocation and temporary slot names, its labeled block-tree count is s_v! W(a_{iv}), since assigning local alphabet labels to its color components gives the canonical family count after division by s_v! and multiplication by the local alphabet factorials. Old blocks lift by local hypertrees with injective slot use at each vertex, exactly as in the one-coordinate proof; their weighted Prüfer factors multiply independently. These local choices and internal fiber trees glue to a colored block tree: connected with correct total block excess n−1. The original coordinate labels stay fixed. For each new color there are precisely q_i components after deleting that color from the resulting tree, to which its symbols can be assigned in q_i! ways. Divide by the temporary slot permutations, free on fully assigned distinct words, canceling all s_v!. This yields the formula.

For one new color W=1/s!, reproducing the earlier theorem. For k binary new colors in a binary base, a_{iv} is 0 or 1, each color belongs to one vertex, W=(j+1)^{j−2} with j=sum_i a_{iv}. Summing allocations gives Euler's k! coefficient of prod_v SUM_{j>=0} 2^j(j+1)^{j+deg(v)−2} z^j/j!. In particular two binary additions give S²−sum_v 4^{deg(v)}+4sum_v 3^{deg(v)}, S=sum_v 2^{deg(v)}.

## Universal binary-base extremizers

For a binary base, no higher-clique factors remain, so the sum has weights invariant under exchanging complete allocation columns at any two base vertices. Pair allocations with s_v≥s_w and their swaps. Moving one unit of degree from the smaller exponent b to the larger a≥b increases the paired sum: dividing by s_v^b s_w^a gives (u−1)(u^(a−b)−1/u), u=s_v/s_w≥1. Every allocation has nonnegative W. If at least one new alphabet varies, the allocation concentrating all new excess at v and none at w gives strict increase. Thus path and star are unique minimum/maximum degree sequences under ANY simultaneous appended alphabet bank, not just a single new coordinate.

## First seam correction to the degree sequence for arbitrary old alphabets

For a single ternary appended coordinate the formula simplifies to
 L_3(H)=sum_v 3^{deg(v)} + (3/2) sum_{v<w} 2^{deg(v)+deg(w)} c(v,w),
where c(v,w)=(3/4)^{|B|−2} if the pair lies in a common block B and c=1 otherwise. Indeed either both excess units enter one fiber, or they enter separate fibers. In the latter case a common block sees 3 rather than 2*2 in the weighted Prüfer factor. The graph's ordinary and block degree sequences alone need not preserve this seam.

Explicit same-ordinary-degree example (base alphabets 3,2,2,2; 6 words). Both use triangle B={0,1,2}. In H_A append edges 03,34,15. In H_B append 03,34,35. Each edge has its own binary color. Both degree multisets are (3,3,2,2,1,1). Their weighted triangle-pair sums differ: H_A has 64+32+32=128, H_B has 32+32+16=80. The same-vertex contribution is 78 in each; the two-vertex contributions are 414 and 432, giving lifts 492 and 510. The exact difference (3/8)(128−80)=18 identifies the first genuinely mixed old-clique adjacency information rather than an arbitrary failure of dimension recursion. The formula gives a map between the local simplex allocation and the overlap register needed to correct it.

Archive: [rooted-size-change](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/rooted-size-change) and [coherence-vs-cost](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/coherence-vs-cost) distinguish forgetting two coordinates (commuting operation) from uniform inverse transport (nontrivial weight); [one-height](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/shared-height) suggests retaining the entire joint allocation rather than individual coordinate sums. The higher old-clique factor is exactly the mixed seam. This finite theorem does not prove Chan–Pak or the absolute-shtuka conjectures.
