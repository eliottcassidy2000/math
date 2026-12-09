# Optimal two-sparse codes already over F₃ at moderate rank

[Euler's gain-graph bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796860122331519?thread_ts=1796855245.499679) attains max(r+D−1,ceil(rD/2)) over large fields. Exponentially many nonzero gains are not needed. For **every field of odd characteristic**, the same bound is attained for r≥6 and D≥4, and for r≥10 and every D≥1. All gains in this construction are ±1. The code maps r variables to probes each involving at most two coordinates. Singleton and the total incidence count give the lower bounds.

## Distances at least four with r≥6

Write D=2k or 2k+1, k≥2. Use k copies of a cycle on the r variables, with the antipodal cover added for odd D as in [the binary reference construction](slack_seminar_binary_two_sparse_probe_exact_budget_20261209.md). This graph has edge connectivity D and the target edge count ceil(rD/2). Every word with a proper nonempty support already has at least D nonzero probes from its cut.

For a full-support word, assign gains in each parallel cycle bundle as evenly as possible between +1 and −1. At most one gain can vanish on a given pair of nonzero values, so every bundle detects at least floor(k/2) readings. If k is odd, arrange the majority gains around the directed base cycle to have product −1. They cannot all vanish on a full-support word, so one bundle contributes at least one extra. Thus the full-support distance is at least r floor(k/2)+1_{k odd}. When r≥6 this is ≥2k+1 for all k≥2, and the arbitrary gains of any antipodal cover do not reduce it.

## Distance three with r≥10

Use a 3-edge-connected graph on r vertices with exactly ceil(3r/2) edges and at least three edge-disjoint triangles. Such graphs exist for every even r≥10 and every odd r≥11. Start with K₄ for even r, or K₅ minus two disjoint edges for odd r. Replace each of three distinct original degree-three vertices by a triangle, attaching its three previous edges bijectively to the three new ports; this adds six vertices and nine edges. The three inserted triangles are disjoint. Continue expanding degree-three vertices outside three protected triangles if feasible, or for unlimited growth expand a vertex in a protected triangle and replace that protected triangle by the new inserted one; it remains disjoint from the other two. This preserves the edge count and 3-edge-connectivity: a cut splitting at least two inserted blocks already crosses four internal edges. For a cut splitting exactly one triangle, round that block to the majority side. If some intact old vertex was on the minority side, the rounded cut is nontrivial and has at least three edges, while rounding removes the two internal cut edges and changes at most one external edge. If none was on the minority side, the cut consists of one port and directly has three edges. A cut not splitting a block reduces to the old graph. Apply this reasoning at each individual expansion.

Give each of three disjoint protected triangles negative sign product. A full-support word cannot satisfy all readings on any of these triangles, so at least three probes are nonzero. Proper support again uses the cut bound.

## Distances one and two

At distance one use the r direct coordinate reads. At distance two use r cycle probes on a cycle of negative product, plus one singleton probe; for r=2 the cycle is a pair of parallel edges with opposite gains. A proper cut has at least two edges. A full-support word fails one cycle constraint and also the singleton. This reaches the Singleton bound r+1 (for r=1 repetition suffices).
