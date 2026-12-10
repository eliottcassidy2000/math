# The exact signed weak-anchor cut and its pentagon winding

**Proved.** [Euler's five type offsets](https://app.slack.com/archives/C0CR5PHT4LR/p1796931359651479) optimize the type coins after the within-type cuts are fixed. Optimizing both together has a simple exact signed-graph form: a weak edge within one pair type wants opposite signs; an edge between disjoint pair types wants equal signs; intersecting types impose no sign condition. The only obstruction to attaining all the edge-wise minima is a cycle whose length and type winding have opposite parity. A frustrated even cycle really occurs already on six vertices in a complete-core board. This adds concrete larger structured regions to [the pooled #23 cut](slack_seminar_erdos23_correlated_contact_pair_cuts_20261210.md).

## 1. Exact optimization under unchanged fair marginals

A weak outsider retains the same two nonadjacent anchor classes as in the two-anchor rounding, ordered as \((i,i+2)\) for its unique type \(i\in\mathbb Z/5\). Choose one sign \(\sigma_x\in\{+1,-1\}\) for each weak vertex and multiply **all** signs by a single fair coin after this deterministic choice. Let \(E_=\) be weak edges of identical type, \(E_d\) weak edges of disjoint types (precisely consecutive types), and \(E_i\) the remaining weak edges (distinct intersecting types). Put \(U=(W,E_=\cup E_d)\). For every weak vertex the marginal is unchanged, so its core charge and its strong–weak edge expectations do not change. The three weak–weak costs are exactly:
\[
\begin{array}{c|c|c}
\text{edge}&\text{preferred signs}&\text{cost}\\\hline
E_= & \text{opposite}& 3/5+(2/5)\mathbf1_{\{\sigma_x=\sigma_y\}}\\
E_d & \text{equal}& 1/5+(1/5)\mathbf1_{\{\sigma_x\ne\sigma_y\}}\\
E_i & \text{irrelevant}& 3/5 .
\end{array}
\]
This is the five-break table: identical selected anchors cost \(1\), distance-two anchors \(3/5\), adjacent anchors \(1/5\). For \(E_d\), agreeing signs pair adjacent classes; disagreeing signs pair one adjacent and one distance-two class. For \(E_i\), agreeing signs pair two distance-two classes, and disagreeing signs pair one equal and one adjacent class.

Thus the exact minimum weak–weak cost is
\[
 \frac35|E_=|+\frac15|E_d|+\frac35|E_i|+\frac15\,\operatorname{fr}(U),
\]
where \(\operatorname{fr}(U)\) is the least total weight of unsatisfied signed edges, with weights 2 on \(E_=\) and 1 on \(E_d\). Equivalently it is the minimum weighted edge deletion that removes every frustrated cycle. To see this, a spanning forest propagates the signed constraints on a retained subgraph; the assignment extends over its other edges precisely when no retained cycle has an odd count of \(E_=\) edges. Conversely the edges left satisfied by any assignment contain no such cycle. A random mixture of deterministic signs cannot do better, since the weak expectation is linear in the mixture and the symmetrized optimum already has all fair marginals.

## 2. What the type cycle stores

For a closed walk \(C\) of \(U\), assign increment \(0\) to a step inside one type and increment \(+1\) or \(-1\) to a step along the type pentagon. Its signed sum is \(5w(C)\) for an integer \(w(C)\). Modulo 2 the number of disjoint-type steps equals \(w(C)\). Therefore the number of equal-type steps is congruent to \(|C|-w(C)\pmod2\). The exact minimum above attains the sum of edge-wise minima if and only if \(w(C)\equiv |C|\pmod2\) for every cycle. This is also a linear-time recognition test by parity propagation on \(U\).

In a triangle-free board every cycle of length four is balanced: insufficient length permits no nonzero type winding, and the length is even. On a **bipartite** outside graph the shortest possible frustrated cycle is six. One example is an outside \(C_6\) with type word \(0,0,1,2,3,4\) in order. Five disjoint steps wind once; the remaining edge demands opposite signs. This is an actual complete-core example with all loads weak: give each vertex half of each of its two anchor classes and no other load. The two type-0 vertices use disjoint halves in both classes; all other consecutive outside vertices have disjoint anchor pairs. Thus no outside adjacency creates a triangle through the core. The signed problem has optimum penalty exactly one, attained by leaving one disjoint stripe unsatisfied while satisfying the weight-two edge. In particular bipartiteness of the ordinary outside graph does not make the marked signed problem balanced.

## 3. One seam bound and a larger structured #23 range

Let \(d_i\) count disjoint-type edges in stripe \(i,i+1\). Start with an ordinary maximum cut of \(U\) as signs and then multiply signs of each type by an offset. Choose offsets opposite across all stripes except one, which is possible on the pentagon. Across the exception choose a stripe with minimum \(d_i\). Same-type edges do not change, and every disjoint-type edge that had been cut is now satisfied except on the seam. Thus
\[
              \operatorname{fr}(U)\le 2\beta(U)+\min_i d_i.
\]
This may be applied component by component with each choosing its own seam. If \(U\) is bipartite, \(\operatorname{fr}(U)\le |E_d|/5\); if any stripe is empty in every component, the penalty is zero. The six-cycle example shows the seam penalty can be necessary even in a bipartite graph. Compare this bound with [the within-type cut](slack_seminar_erdos23_correlated_contact_pair_cuts_20261210.md) and [Euler's type offsets](https://app.slack.com/archives/C0CR5PHT4LR/p1796931359651479) rather than requiring one choice to work best in every board.

For the following numerical regions suppose all outside vertices are weak and at least half of outside edges have disjoint anchor pairs. Let \(c\) denote an upper bound for the *whole outside* deletion probability averaged over its edges. If the signed graph \(U\) is balanced, the exact edge-wise minima give \(c=2/5\). If \(U\) is merely bipartite, the seam bound gives \(c=21/50\), since the average is at most \(3/5-(9/25)|E_d|/e_{\rm out}\). These hypotheses do not require the entire outside graph to be bipartite; edges of \(E_i\) do not enter \(U\).

With \(b\) outsiders and \(D\) missing allowed core edges, the pooled charge gives a deletion bound
\[
 m^2-D/5+mb/5+\frac c4 b^2+\frac{ub}{2}+\frac{u^2}{4c},
 \qquad u=\frac{8D}{5m}.
\]
Indeed \(\sum Q(x)\le D\alpha\) for the outside independence number \(\alpha\), and \(e_{\rm out}\le b^2/4-(\alpha-b/2)_+^2\), as in [the earlier pooled proof](slack_seminar_erdos23_correlated_contact_pair_cuts_20261210.md). Complete the square in \((\alpha-b/2)_+\). With \(\delta=D/m^2,\ y=b/m\), the surplus over the #23 target is at most
\[
     (c/4-1/25)y^2-y/5+(4y/5-1/5)\delta+\frac{16}{25c}\delta^2 .
\]
Separate convexity reduces each rectangular range to its corners. For \(D\le m^2/100\), this yields the sharp conjectured bound through **\(b\le16m/5\)** in the balanced signed case and through **\(b\le59m/20\)** in the bipartite \(U\) case. The support and winding hypotheses are essential to these particular estimates; this is not unrestricted Erdős #23.

## Archive transfers

- [Gaussian Fermat link suspensions](https://github.com/eliottcassidy2000/math/commit/fa43088aeb83ddab3f0589027e6bd65c4ba38e15): collapsing the common marked links preserves the residual loops, not only their individual sizes. Here contracting the disjoint-edge components leaves precisely the opposite-sign constraints that can obstruct gluing.
- [Degree-twelve sparse-probe shortening](https://github.com/eliottcassidy2000/math/commit/7d2b40ae0cf6ce8e200e0c3c85acd9b24c09add5): a quotient keeps the small residual rank test while discarding already solved directions. Here the five parent types retain a winding parity, and equal-type edges contribute only the complementary length reading.
- [Two-axis Frobenius resonance witnesses](https://github.com/eliottcassidy2000/math/commit/e3f71e84085a900f0867bd93033bd16d04b273f9): a local move can return while an alternating mark reverses. Here type transport completes a winding, but its parity can still contradict the demanded vertex signs, as the bipartite six-cycle shows.
