# Overlapping shortest detours: charge crossing edges, not copies of vertices

**Proved.** Let B be the crossing graph of a maximum cut of a connected simple triangle-free **unweighted** graph G. If B is a cactus (all its blocks are edges or cycles), then
$$
\Gamma=\sum_{uv\text{ uncut}}(d_B(u,v)+1)^2\le N^2 .
$$
Consequently this holds at **every** maximum cut whenever G has cycle rank at most three. Two odd cycles whose intersection is exactly one path form a theta; adding a third by one new ear has rank at most three, even if the new ear ends at internal sites of the old theta. The result also has examples of three overlapping shortest detours at rank four. This is a distinct extension of the [weighted internally disjoint theta proof](../erdos23_session_synthesis_20261130/THETA.md). It does not assert a heterogeneous product-weight bound for all overlapping ears, or the unrestricted [suggested squared-detour bound](https://arxiv.org/html/2606.28041v1#S7).

## 1. A shared resource is a cut, not a vertex list

The crossing graph B is connected, since flipping a crossing component with an edge leaving it would strictly improve the cut. Put M=E(G)∖E(B), and choose a shortest crossing path P_f for each f in M. Each has even length d_f≥4.

A cut of B with just one crossing edge (a bridge) can separate at most one edge of M. Thus a bridge appears in at most one P_f. A block cycle of B is even, of length m. Deleting antipodal edges divides B into two sides with exactly those two crossing edges. A shortest path uses at most half of that cycle, so it cannot use both edges from one antipodal pair. Hence **the combined load of the two antipodal edges is at most two** across all P_f. In particular, if ℓ_f is the arc length used by P_f in that cycle, then Σ_f ℓ_f≤m and each ℓ_f≤m/2. Shortest paths may still overlap along an individual edge; there is no requirement that one chooses a disjoint collection.

Summing the bridge budgets and the antipodal budgets over blocks gives Σ_f d_f≤|E(B)|. Equivalently, these are the threshold cuts of an isometric ℓ₁ embedding on every block and hence on their cactus gluing; compare the [network cut metric](../erdos23_session_synthesis_20261130/NETWORK.md). This is the analogue of the [shared-class Petersen/pentagon ledger](../conjectures_io_pentagon_satellites_totient_support_20261130/SHARED_CLASSES.md): a shared object supplies its capacity once, no matter how many demands want it. Here the windows are antipodal cuts and not Petersen classes.

## 2. One even cycle, including the square

The case with one crossing cycle makes the overlap explicit. Its length is m, and there are N−m bridge edges. For each defect write d_f=T_f+ℓ_f, with T_f the number of bridges on its chosen path. Thus Σ_f T_f≤N−m. First handle defects with ℓ_f>0.

If m≥6, then (ℓ+1)²≤mℓ for integers 1≤ℓ≤m/2: the ratio ℓ+2+1/ℓ is bounded by the larger of its endpoint values. The antipodal budget gives Σ(ℓ_f+1)²≤m². By the Euclidean triangle inequality,
$$
\|(T_f+\ell_f+1)_f\|_2\le \sum_f T_f+m .
$$
Both sums here are restricted to ℓ_f>0.

For m=4 there is at most a budget of four arc edges. If at most one defect uses the square, the same inequality follows from ℓ+1≤3. If at least two use it, Σ(ℓ_f+1)²≤18; the arc lengths are 1 or 2. But each such detour needs T_f≥2, since d_f≥4. For any nonnegative vector with two coordinates at least 2, its sum exceeds its norm by at least 4−√8 (the difference is nondecreasing in every coordinate). This more than pays for √18−4. So the same inequality still holds.

Let A=m+Σ_{ℓ_f>0}T_f. Every remaining defect uses bridges only, with T_f≥4. Adding its price (T_f+1)² to the squared budget costs no more than adding T_f to the linear budget: (A+T_f)²−A²−(T_f+1)²=2(A−1)T_f−1≥0. Add these one at a time. The final budget is m+Σ_f T_f≤N. No shared articulation vertex, arc or tree segment was counted twice.

## 3. Arbitrarily many cactus blocks in the crossing graph

Write c for the number of crossing cycles. The tree case follows from Σd_f≤N−1 and d_f≤N−1, using that (x+1)²/x is nondecreasing for x≥1. The one-cycle case is above. If c≥2, then
$$
E_B=N-1+c,\qquad D=\operatorname{diam}B\le N-1-c=:D_0,\qquad c\le (N-1)/3.
$$
The diameter inequality holds because each cycle of length m contributes at most m/2 to one shortest path, while it accounts for m−1 of the vertices beyond a root. Summing the cut budgets and bounding price per unit distance gives
$$
\Gamma\le E_B(D_0+1)^2/D_0=N^2-(c-1)^2+(N-1+c)/(N-1-c).
$$
The ratio on the right is at most 2. This settles c≥3. For c=2 and N>7 that ratio is strictly below 2, so the integrality of Γ settles the case. At c=2,N=7 the crossing graph comprises two squares glued at a vertex, with no further edges. There is only one unordered pair at distance four (their two antipodes to the attachment). As all defects have even distance at least four, Γ≤25.

For a graph G of cycle rank at most three, an optimum with at most one defect trivially has Γ≤N² (a shortest path is simple), and otherwise its crossing graph has cycle rank at most one. This proves the full first three-ear case, including subdivisions of K₄, not just the nested theta in which both new endpoints stay on the same shared path. Balanced integer blow-ups inherit the result by giving each class the base coloring; both sides scale quadratically. Even an optimum that splits twin classes can be compared to randomly rounded class cuts, as in the [previous rounding proof](../erdos23_session_synthesis_20261130/NETWORK.md): every rounded cut is optimal, and every rounded path lifts when the original endpoints have the selected sign.

## 4. An actual three-detour overlap, and one weighted case

Start with a crossing 8-cycle labelled 0,…,7. Use three demands between core roots (0,1), (1,3), (0,3), but put the six endpoints at tips of private tree tails. Give the root pairs tail lengths (1,2), (1,1), (1,2), respectively. Add one defect edge for each pair of tips. The shortest core arcs have lengths 1,2,3 and the third reuses both previous arcs. The total detour lengths are 4,4,6; the odd circuit lengths are 5,5,7. Each tree edge is used by exactly one demand; on the core the projected demands form a triangle so a nontrivial core cut separates at most two. For any cut, a defect whose separated tips disagree with their root-separation status can be charged to one of its own separated tail edges. This proves optimality of the displayed cut. The exhaustive verifier confirms Γ=99≤16², and that the graph is triangle-free. The example's cycle rank is four.

**A weighted common-layer theorem.** Give each vertex mass w_v and each edge price w_u w_v. For a maximum cut, suppose all defects go from a set L₀ of vertices on the same crossing side to the same distance-D layer of B measured from L₀; each defect has crossing distance exactly D. There can be any number of overlapping shortest detours. Let s_i be the total mass in layer i, and A the sum of the defect prices. Every prefix-layer cut up to D separates all defects, so s_i s_{i+1}≥A: bipartiteness and the single side of L₀ ensure B edges pass only between adjacent layers. Also s₀s_D≥A, since the product includes each actual defect price. Summing the inequalities s_i+s_{i+1}≥2√A around this cycle of **disjoint layers** gives W≥(D+1)√A and hence Γ≤W². This proves the weighted one-defect statement for arbitrary B and the equal-distance common-root case for arbitrary numbers of defects. It does not settle distinct weighted distances sharing a path: the prefix demand can then decrease, and the closing product is no longer at a single last layer.

Run `python3 verify.py` to replay the three-detour configuration and the numerical bounds.
