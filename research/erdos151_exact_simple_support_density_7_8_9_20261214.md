# Sharp density thresholds for the simple support chart, at seven, eight and nine sites

**Result.** If a marked-center chart has 7, 8, or 9 simple parents, then respectively 10, 13, or 15 distinct supports on those parents force a safe exchange, regardless of whether the maximum-degree vertices touch free edges. These thresholds are sharp for the local square-and-wedge model, even if its witness host is required to have maximum degree at most nine. This is not a marked-center contact lemma: it does not force these densities in the full problem.

This sharpens the [degree-moment thresholds](https://github.com/eliottcassidy2000/math/blob/b91d41e563d48d1e58ff82cf6cac0fd53ea59de0/research/erdos151_global_wedge_degree_moments_marked_centers_20261214.md). The atlas entry point is [wedge-square spins and capacity](https://github.com/eliottcassidy2000/abstract-structures/blob/f8d490071a0428dd19e83b696f800bea21171b56/concepts/marked-link-extension/wedge-square-spins-and-capacitated-hall.md). In the absence of a safe exchange the [six-cell obstruction](https://github.com/eliottcassidy2000/math/blob/d2bbd1281966d90aa5500741943bee7bbd6497ce/research/erdos151_no_touch_degree_nine_no_budget_20261214.md) makes the simple support graph triangle-free and K₂,₃-free. We prove the exact edge maxima for those two forbidden subgraphs: **9, 12, 14**.

## Seven sites: two columns cannot reuse a pair

Suppose there are at least ten edges and choose a vertex v of maximum degree Δ, with neighbor set A and remaining set B. The set A is independent, and each vertex of B sends at most two edges into A (these are common neighbors with v). If Δ≥4, the estimate Δ+2|B|+floor(|B|²/4) is at most nine. If Δ≤2 there are at most seven edges. So Δ=3 and |B|=3.

Writing c for the number of cross edges, we need either c=6 and an edge in B, or c≥5 and a path of two edges in B. In the first case each B vertex has two A-neighbors, and adjacent B vertices would need disjoint two-subsets of a three-set. In the path case, if the middle vertex sends two edges to A, each leaf can send at most one, leaving c≤4. If the middle vertex sends one, c≥5 forces both leaves to send to the very same other two vertices of A. Those two vertices have three common neighbors (v and both leaves), impossible. If the middle vertex sends none, c≤4 again.

## Eight sites: a saturated two-step matrix forces regularity

It suffices to rule out exactly thirteen edges, by deleting edges from a putative denser example. There are fifteen unordered nonedges. Every two-edge path has nonadjacent endpoints, and each nonedge supports at most two paths. Thus the sum of binomial(d,2) over the eight degrees is at most thirty. At total degree 26, balancing the integer degrees gives at least thirty, with six degrees 3 and two degrees 4. Every nonedge therefore has precisely two common neighbors.

Let A now denote the adjacency matrix, J the all-ones matrix, and L the diagonal degree matrix. The two-step identity is A²=L+2(J−I−A). Commute both sides with A. The (i,j) entry yields (2−A_ij)(d_i−d_j)=0. All degrees are equal, contradicting total degree 26. This is a direct transfer from a two-step multiplicity matrix to a rigidity constraint on the original graph.

## Nine sites: four residual sites are enough

Assume at least fifteen edges and partition at a maximum-degree vertex as in the seven-site proof. If Δ≤3, there are at most thirteen edges. If Δ≥5, the bound Δ+2|B|+floor(|B|²/4) is at most thirteen. Hence Δ=4, |B|=4. There must be either at least seven cross edges and a four-cycle in B, or eight cross edges and exactly three edges in B.

* If B is a four-cycle, each vertex of A can meet at most two sites of B, and only in an opposite pair. Seven cross edges force at least three such pairs from A. There are only two distinct opposite pairs. A repeated pair gives its two A-sites three common neighbors, counting v.
* If B is a four-vertex path, eight cross edges force each A-site to meet two nonadjacent B-sites: a path on four vertices has independence number two. There are only three nonadjacent pairs, so one repeats.
* If B is a three-leaf star, eight cross edges force each B-site to meet two A-sites. The center's two A-neighbors cannot serve any leaf. All three leaves must therefore use the other pair of A-sites, again forbidden.

## Sharpness within the degree-nine local model

For eight sites take the cube (12 edges); for seven delete a vertex from it (9). For nine start with a six-cycle, attach u to one alternating shore and v to the other, and add the path u–z–v (14). All three graphs are triangle-free and have codegrees at most two; the last can be checked by the three types of site (ring, u/v, and z).

Use the [simultaneous square-and-wedge realization](https://github.com/eliottcassidy2000/math/blob/169c0b6411a286b160f30c33fbbac641f666cc76/research/erdos151_wedge_blocker_exact_k23_boundary_20261214.md): orient each square cyclically and choose one blocker for each wedge not in a square. At a mate of a site a, an upper bound on the number of assigned blockers is W_a−s_a, where W_a=sum_{b∼a}(d_b−1) counts wedges ending at a and s_a counts squares containing it. Each such square uses two ending wedges but pays exactly one slot to the mate. Including the parent edge and the charged support edges gives mate degree at most 1+d_a+W_a−s_a.
* In the cube, d=3,W=6,s=3. In the cube with a vertex removed, any site of degree three has at least two surviving squares, and any site of degree two has W≤4. Thus no mate exceeds eight.
* In the nine-site witness, (d,W,s)=(4,7,3) at u,v, (3,7,3) at the ring sites, and (2,6,0) at z. The respective bounds on mate degree are 9, 8, and 9.

A representative D_ab has its two parent edges plus at most (d_a−1)+(d_b−1) candidate blocker edges, hence degree at most d_a+d_b≤8 in all these hosts. A parent has degree 2+d_a, and the center has degree at most nine. These are genuine charts in bounded-degree hosts, but the witnesses only block the prescribed local square and wedge families. Other safe exchanges can exist.

A separate exact enumeration over maximum-degree pivots agrees with the three maxima. The proof above needs no enumeration.
