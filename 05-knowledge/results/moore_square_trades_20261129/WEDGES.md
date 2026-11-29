# Whole families of sharp wedge orientations and what a square can hide

**PROVED.** In a diameter-two Moore graph of odd degree, fix all the complementary arcs of a tournament that maximizes the number of cyclic triangles supported on two graph edges. The possible orientations of the remaining graph edges form one Boolean cube. Its coordinates are pairwise vertex-disjoint edges. By contrast a square-rich graph on the proposed 3,250 sites attains the same fraction \(29/57\) and can admit 1,625 simultaneous independent graph-edge flips with zero new complementary requirements. [Inherited one-edge theorem](../moore_chanpak_wedge_and_two_edit_repairs_20261129/README.md) · [Exact controls](wedge_phase.py)

## The cost of reversing an arbitrary edge set

Write \(i_v,o_v\) for the old indegree and outdegree on the graph alone. Both orientations are assumed balanced to within one. For a set \(F\) of graph edges to reverse let \(a_v\) be its old outgoing degree and \(b_v\) its old incoming degree. Starting from a uniformly random sharp completion of the old orientation, the minimum number of additional complementary reversals needed for sharpness after the move has the exact law
\[
 R+\operatorname{Binomial}(N,1/2),\qquad
 R=\sum_v a_v b_v,\qquad
 N=\sum_v\big[a_v(o_v-a_v)+b_v(i_v-b_v)\big].
\]
The count of reversed graph edges itself is additional. At a midpoint \(v\), an old directed wedge with both arcs reversed is still directed, now demanding the opposite closing bit. This accounts for \(R\). Each newly directed wedge pairs a reversed arc with one unflipped arc formerly on the same side. This accounts for \(N\). Every pair of wedge ends has a unique midpoint in a Moore graph. The \(R\) old bits therefore all contradict their old settings and the \(N\) new bits were mutually independent and unconstrained. No further closing bit changes. A directed cycle of length \(\ell\) can always be reversed with balance unchanged. Its additional cost is \(\ell+\operatorname{Binomial}(\ell(d-2),1/2)\).

If the complement is fixed, sharpness in both configurations gives \(a_v b_v=0\) for every \(v\). Balance then allows at most one reversed incident edge per vertex. Hence \(F\) is a matching of edges, each individually eligible by the direction of the local degree imbalances. Conversely, reversals of disjoint individually feasible edges act on distinct midpoint bits, so any collection of them works at once. Two eligible individually feasible edges cannot share a vertex: they formerly lie on the same side of the common midpoint, and they would demand opposite directions on the complementary edge between their other endpoints. This proves the cube statement. For even degree, exact balance and \(a_v b_v=0\) imply \(F\) is empty.

For a fixed balanced starting orientation let \(B\) be the graph of eligible individual flips and put \(p=2^{-(d-1)}\). If \(X\) is the dimension of the random cube, its probability generating function is
\[
 \mathbb E z^X=\sum_{M\text{ matching in }B}p^{|M|}(z-1)^{|M|}.
\]
Expand \(\prod_{e\in B}[1+(z-1)\mathbf1_e]\), with \(\mathbf1_e\) indicating feasibility. The joint probability is zero on supports with an incident pair, and is \(p^{|M|}\) on matchings by uniqueness of their newly required wedge-end bits. The coefficient attaining the earlier union bound is now determined by the *matching counts* of the imbalance cut. This statement conditions on the existence of the Moore graph at degree 57.

## Squares create competing directions, or redundant copies

For any orientation of any triangle-free support graph, let \(u_{xy}\) and \(v_{xy}\) be the numbers of directed two-step paths between a pair of nonadjacent sites in its two directions. The maximum marked cyclic-triangle count over complementary orientations equals
\[
 \sum_w i_w o_w-\sum_{\{x,y\}}\min(u_{xy},v_{xy}).
\]
The number of directed squares is \(\tfrac12\sum_{\{x,y\}}u_{xy}v_{xy}\), since each has two opposite pairs. Thus balance and absence of *directed* squares suffice for wedge sharpness. The Moore construction needs absence of *all* squares in the disjointness graph. Repeated paths in the same direction have a single closing bit.

Here is an exact example at the requested size. Set \(m=1625,d=57,k=28\). Join left \(L_i\) to right \(R_{i+t}\) for \(0\le t\le56\) modulo \(m\). The graph is regular and triangle-free, with exactly \(m\binom{57}{3}=47,547,500\) squares: two left sites separated by short circular distance \(h=1,\ldots,56\) have \(57-h\) common neighbors. Orient offsets \(t\ge k\) left to right and the others right to left. Each directed two-step advances by a displacement between 1 and 56 on its side's circle. Give every such pair the reverse tournament orientation. This closes every directed wedge, attaining the exact \(2,639,000\) triangles while using only \(2m\cdot56=182,000\) distinct forced complementary bits. In particular the 29/57 measurement cannot witness the absence of squares. The 3,250 cycles whose disjointness graph is this band can be constructed by the prior linear-support rule. The tournament orienting wedges here has the 3,250 *cycle labels* as its vertices. [Disjointness realization](../moore_chanpak_inverse_20261129/NEIGHBORHOODS.md)

All arcs of offset \(28+j\), \(0\le j\le28\), are eligible under the balance test. Reverse one. For each smaller high offset \(28+h,\ 0\le h<j\), one new two-step path in each side travels backwards by \(j-h\), in conflict with the \(j-h\) old forward paths at that separation. All larger offsets give forward paths. Every conflict has exactly one path on the smaller side. Consequently the graph acquires **exactly** \(j(j+1)/2\) directed squares and its optimum falls by **exactly** \(2j\). At \(j=0\) zero new bits are imposed, since all new positive distances already have their closing direction. Any subset of the 1,625 matching arcs at offset 28 can flip with the same completion: all directed two-step displacements still lie between 1 and 56. Equality at zero displacement would repeat the same offset-28 edge immediately, which its orientation forbids. This sharp zero-cost case stands alongside the Moore fiber's 56 genuinely new directions for an eligible single flip.

The band has no directed six-cycle in these orientations, since three successive positive two-step displacements sum to at most 168, strictly less than 1,625. For a true Moore graph some sharp orientation has over eighty million directed six-cycles. [Six-cycle lift and proof](HEXAGON-LIFT.md)
