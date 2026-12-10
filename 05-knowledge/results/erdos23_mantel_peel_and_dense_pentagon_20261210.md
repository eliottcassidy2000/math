# A Mantel peel and an independent-set deficit sharpen the Erdős #23 pentagon cut

**Proved, restricted.** Use the [balanced partial pentagon setup and weak-anchor rule](slack_seminar_erdos23_correlated_contact_pair_cuts_20261210.md): a triangle-free graph with five core classes of size \(m\), \(D\) missing edges from the allowed consecutive class pairs, and \(b\) outside vertices, each with at most \(m/2\) neighbors in any one core class. If \(D\le m^2/100\), the sharp \((5m+b)^2/25\) bipartization bound follows in either of these two cases:

* \(b\le 3209m/1000\), and at least half of all outside edges join disjoint weak-anchor pairs. No bipartiteness hypothesis on the outside support is needed.
* \(b\ge 3m\) and the outside edge count is at least \(2419b^2/10000\), **without any condition on the anchor-pair frequencies**. There is no upper bound on \(b\) in this second case.

These statements do not resolve unrestricted Erdős #23. In particular, the second certificate requires near-Mantel density, not merely many outsiders.

## 1. Two separate ways to control outside cut loss

Let \(e\) be the outside edge count, \(f\) the smallest number of uncut outside edges, and \(\alpha\) its independence number. Assume \(b>0\), since a pure core already has the bound by averaging its five breaks. Put \(z=\sqrt{1/4-e/b^2}\) and \(r=(\alpha/b-1/2)_+\), so \(0\le r\le z\le1/2\). The ordinary neighborhood cut gives \(f/b^2\le z^2-4z^4\): for a uniform root the independent neighborhood cuts at least the expected squared-degree sum divided by \(b\), which is at least \(4e^2/b^2\).

**Independent-set deficit.** If \(r>0\), there is the additional bound
\[
         \frac f{b^2}\le \frac{1/2-r}{2r}(z^2-r^2).
\]
Take an independent set \(I\) of maximum size \(a=\alpha\), with complement of size \(s=b-a\). Let \(M\) count missing cross edges and \(E'\) count edges in the complement. For an edge in the complement the endpoints have disjoint neighborhoods in \(I\), so their two cross deficits sum to at least \(a\). Summing over complement edges gives \(aE'\le(s-1)M\) when \(s\ge1\). Also \(e=as-M+E'\), which gives \(e\le as\) since \(s\le a\). If \(r>0\), use \(s\) in place of \(s-1\); solving for \(E'\) gives the asserted bound since \(f\le E'\). The case \(s=0\) is immediate. For \(\alpha\le b/2\), \(r=0\) and this readout is not used. The inequality \(r\le z\) follows from \(e\le as\) when \(r>0\).

**Mantel peel.** There is some real \(k\in[0,1]\) with \(g(k):=k/10-k^2/20\le z^2\) such that
\[
                   \frac f{b^2}\le k\sqrt{z^2-g(k)}+\frac{k^2}4.
\]
Repeatedly delete a vertex of degree at most two fifths of the current order until the remainder is bipartite. Such a vertex exists in any nonbipartite triangle-free graph: on a shortest odd cycle of length \(h\ge5\), each vertex of the graph has at most two neighbors on the cycle. Indeed an exterior vertex's two cycle neighbors must be at even arc distance exactly two along the even arc, or the other arc closes a shorter odd cycle. Three pairwise admissible neighbors would form a triangle of steps of size two in an odd cycle of length at least five, which is impossible. The shortest cycle is chordless, so the interior vertices also have just two neighbors on it. Sum the degrees of the cycle vertices to obtain minimum degree at most \(2b_{\rm current}/h\le2b_{\rm current}/5\).

For one deletion at order \(N\), the defect \(N^2/4-e\) decreases by at least \(N/10-1/4\). After deleting \(kb\) vertices the remaining defect divided by \(b^2\) is therefore at most \(z^2-g(k)+O(1/b)\). In a bipartition of the remainder the number of missing cross edges is at most this remaining defect before normalization. For any deleted vertex, its two neighbor sets in the remainder have no cross edge between them, so the product of their sizes is at most the missing-cross count. Place that vertex on the shore of which it has fewer neighbors. Its uncut edges to the remainder cost at most the square root of the remaining defect, and all edges among the deleted vertices cost at most \((kb)^2/4\) by the neighborhood proof of Mantel's bound.

The displayed assertion is exact, not an asymptotic assumption on the input. Apply the argument to equal blow-ups of the outside graph. Edge counts and bipartization numbers scale by the square of the blow-up factor. For the latter, a fractional cut of the original clone sets has a multiaffine objective, so fixing coordinates successively to endpoints does not worsen its value. Pass to an accumulation point of the deleted fractions; the error term tends to zero, and the normalized starting defect and optimum are unchanged.

## 2. Break-dependent cut with at least half disjoint pairs

The [break-dependent formula](slack_seminar_erdos23_signed_anchor_winding_20261210.md#4-allowing-the-signs-to-see-the-break-removes-the-winding-obstruction) charges any outside edge with non-disjoint types a baseline at most \(3/5\), and disjoint types \(1/5\). The additional charge is at most \(2f/5\): take one outside cut attaining \(f\) and restrict it to the five active graphs. An uncut edge is counted at most twice. Thus the outside charge is at most \(2e/5+2f/5\) under the frequency assumption. The inherited core charge is at most \(m^2-D/5\), and the core-to-outside charge is at most \(mb/5+8D\alpha/(5m)\), pooling the adjacent-load rectangles.

Write \(x=D/m^2,\ y=b/m\). The surplus over the desired bound, divided by \(m^2y\), is at most
\[
 \frac{3y}{50}-\frac15+\left(\frac45-\frac1{5y}\right)x
      +\frac85xr+yT,
\quad T=\min\left\{-\frac85z^4,\ \frac25(P-z^2),\ \frac25(A-z^2)\right\},
\]
where \(P=k\sqrt{z^2-g(k)}+k^2/4\), \(A=(1/2-r)(z^2-r^2)/(2r)\), and the \(A\) term is omitted at \(r=0\). Any \(k\) supplied by the peel may be used.

Here are the reductions for the numerical endpoint. For \(0<y\le1\), use \(\alpha\le b\) and the quartic cut bound \(2e/5+2f/5\le b^2/10\). The surplus divided by \(m^2\) is at most \(3y^2/50-y/5+(8y/5-1/5)x<0\). For \(1\le y\le3209/1000\), \(x\) maximizes these bounds at \(1/100\). On \(0\le z\le1/4\) all three branches are increasing in \(y\), since \(T\ge-2z^2/5\ge-1/40\). For \(z\ge1/4\), bound \(r\) by \(z\) and use the quartic branch alone; the expression decreases in \(z\) for \(y\ge1\), and its value at \(1/4\) increases in \(y\). It remains to check the endpoint \(x=1/100,\ y=3209/1000\), \(0\le r\le z\le1/4,\ 0\le k\le1,\ z^2\ge g(k)\).

The [exact endpoint replay](../../04-computation/experiments/erdos23_mantel_peel_endpoint_20261210.js) does that check with 648 terminal dyadic boxes. For each box use the upper endpoint of \(r\) for its positive term, the lower endpoint of \(z\) for negative powers, and monotonicity of \(g(k)\) to bound the radicand by \(z_{\rm hi}^2-g(k_{\rm lo})\). Round the square root upward on an integer grid. For \(r_{\rm lo}>0\) the \(A\) branch is bounded using the upper endpoint of \(z\) and the lower endpoint of \(r\); both factors in \(A\) are then nonnegative and bound their actual values from above. Discard infeasible boxes and stop whenever any branch certifies nonpositive surplus. All comparisons use integer arithmetic.

## 3. Dense board without an anchor-frequency restriction

This time use an outside minimum-deletion cut and flip its two shores with one fair coin, independently of the chosen core coloring. This pays \(f\) outside and precisely half of all core-to-outside edges. If the outside loads at \(v\) are \(a_i(v)\), put \(l_i=2a_i(v)/m\in[0,1]\). The elementary inequality
\[
              \sum_i l_i-\sum_i l_i l_{i+1}\le 2
\]
follows by maximizing the multiaffine left side at a cube vertex: on a proper nonempty subset of the pentagon the difference counts its runs, at most two, and the empty and whole selections give zero. Consequently \(\sum_i a_i(v)\le m+2Q(v)/m\), where \(Q(v)=\sum_i a_i(v)a_{i+1}(v)\). Each adjacent core pair counted in \(Q\) must be missing, and its common neighbors outside form an independent set. Hence \(\sum_vQ(v)\le D\alpha\). The new core-to-outside charge is at most \(mb/2+D\alpha/m\), with no assumptions about disjoint edge types.

For \(z\le9/100\), \(g(k)\le z^2\) forces \(k\le17/200\), because \(g(17/200)>81/10000\) and \(g\) increases on \([0,1]\). Thus \(g(k)\ge(19/200)k\) and the maximum of \(k\sqrt{(9/100)^2-(19/200)k}\) is \(2(9/100)^3/[3\sqrt3(19/200)]\). Adding \((17/200)^2/4\) gives less than \(49/10000\), even using \(\sqrt3>17/10\). Thus \(f/b^2<49/10000\). With \(\alpha/b\le 59/100\), the surplus divided by \(m^2y\) is at most
\[
       \frac1{10}-\frac{351}{10000}y+
                 x\left(\frac{59}{100}-\frac1{5y}\right).
\]
For \(y\ge3\) this increases with \(x\) and decreases with \(y\). At \(x=1/100,\ y=3\) it is \(-1/15000\). This proves the second range entirely by inequalities. More generally the same cut gives a direct parameter test using any of the three available values of \(f/b^2\).

## Archive route

The five-break quartic estimate prompted comparing the distance from Mantel's edge bound with the tighter independent-set deficit rather than replacing one with the other. The [Collatz orbit-class packet](https://github.com/eliottcassidy2000/math/commit/efc2cd56fd754d150c45cf6d68bd8fc711615644) suggested using two observables before collapsing to a single scalar. The [Euler-aware support audit](https://github.com/eliottcassidy2000/math/commit/4cfb0a356fdea28336f872e04f30b954a8893427) suggested charging repeated incidences by their actual multiplicities. The [Hasse deletion archive](https://github.com/eliottcassidy2000/math/commit/f45d105d129b6933623e0b3b6405c62a80dea6a2) suggested keeping the deleted and retained parts separate until their losses could be evaluated. For the wider triangle-free cut problem see [Balogh–Clemen–Lidický](https://arxiv.org/abs/2103.14179); no asymptotic theorem from that paper is needed in these two regions.
