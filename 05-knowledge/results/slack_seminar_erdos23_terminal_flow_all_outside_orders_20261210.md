# Terminal-flow certificates and all outside orders in two partial-pentagon regimes

This combines [Euler's boundary fields](https://app.slack.com/archives/C0CR5PHT4LR/p1796931557258779), [Shannon's pinned minimum cut](https://github.com/eliottcassidy2000/math/commit/de445e913485f8a9c0ac93d7d4684406ad5f9d63), and [the five active cuts with pooled missing rectangles](slack_seminar_erdos23_signed_anchor_winding_20261210.md). The exact pinned problem gives a cut–flow certificate for whether a component should abandon its internal bipartition. A separate sparse/dense splice proves the sharp Erdős #23 bound for **every outside order** under two explicit structured hypotheses. It is not a proof for arbitrary triangle-free graphs.

## 1. Exact residual flow for a bipartite active component

Fix one core break. Fix the colors outside the current active component \(C\). For \(x\in C\), let \(d_x\) be its cost to fixed vertices when colored \(+\), minus its analogous cost when colored \(-\). Pick a proper bipartite sign pattern \(\tau\) on \(C\), choosing its orientation to have \(\sum_x h_x\le0\) for \(h_x=\tau_xd_x\). Thus \(\tau\) is the better of the two component orientations that cut every internal edge. Reversing precisely a set \(S\subseteq C\) changes the total monochromatic cost by
\[
                     |\partial_C S|-\sum_{x\in S}h_x .
\]
The **exact additional gain** over the better proper orientation is
\[
 \Gamma_C=\max_{S\subseteq C}\bigl(h(S)-|\partial_C S|\bigr)
        =\sum_{h_x>0}h_x-\operatorname{maxflow}(s,t).
\]
For the network put source-to-\(x\) capacity \(h_x\) at positive sites, \(x\)-to-sink capacity \(-h_x\) at negative sites, and unit capacity in each direction along internal edges. A source side \(S\) has cut capacity \(\sum_{h_x>0}h_x-h(S)+|\partial_C S|\), giving the equality. Weighted edges simply replace cardinality by total boundary capacity.

In particular a proper orientation is already globally optimal if and only if the positive boundary load can be routed to the negative boundary load through the active graph without exceeding edge capacity. The total component imbalance alone does not certify this. On the four-vertex path take \(h=(1,1,-1,-1)\): each individual field is no larger than its active degree, and the total is zero, yet reversing the first two vertices gains one. This example is realizable as pinned neighbor counts by giving each site the requisite number and color of private fixed leaf neighbors. No greedy rule based only on pinned single vertices would find the gain.

If all boundary fields are scaled by \(\lambda\ge0\), the precise first defect threshold is
\[
 \lambda_*=\min_{S:h(S)>0}\frac{|\partial_C S|}{h(S)}
\]
(with infinite value for an empty minimum). The proper orientation remains optimal through the threshold; above it the additional gain is the upper envelope of the finitely many affine island gains. Max-flow/min-cut gives primal and dual certificates without enumerating islands.

The same methodology gives a parameterized exact solver even when the active graph is not bipartite. For any known odd-cycle transversal \(Z\), enumerate its \(2^{|Z|}\) color assignments. Treat \(Z\) as fixed with its assigned colors and add all fixed-fixed costs. The remaining active graph is bipartite and solved by one flow per assignment. In particular an explicitly known \(k\)-edge bipartization certificate gives such a \(Z\) of at most \(k\) vertices by choosing one endpoint of every removed edge. One transversal of the weak relevant graph can be reused across all five breaks by taking its intersection with the active sites.

## 2. An all-orders splice when the whole outside graph is bipartite

Let a balanced partial pentagon core have \(m\) vertices per class, \(D\le m^2/100\) missing allowed edges and \(b\) outsiders. Assume:
1. The outside graph is bipartite and every outside vertex is weak (no individual core load exceeds \(m/2\)).
2. The total number of core–outside edges is at most \(mb\). This holds in particular if every outsider has actual support in at most two classes.
3. At least one third of the outside edges join disjoint designated anchor pairs (the same weak two-anchor choice as in the earlier proof).

Then the sharp \((5m+b)^2/25\) deletion bound holds for **every \(b\)**; no coherence of active boundary fields is needed.

For \(b\le5m/2\), each of the five active graphs is bipartite. The break-dependent fair scheme from the signed cut paper thus has no active deletion penalty. Disjoint-type outside edges cost \(1/5\); the other weak–weak edges cost \(3/5\). The average edge coefficient is at most \(c=7/15\). The earlier pooled bound applies with normalized surplus
\[
  \left(\frac c4-\frac1{25}\right)y^2-\frac y5
  +\left(\frac{4y}5-\frac15\right)\delta+\frac{16}{25c}\delta^2,
  \qquad y=b/m,\quad \delta=D/m^2.
\]
Check the four corners of \([0,5/2]\times[0,1/100]\) by separate convexity. At \(y=5/2,\delta=1/100\) the value is \(-1/48+9/500+3/21875<0\); the others are immediate.

For \(b\ge5m/2\) keep a proper cut of the entire outside graph and randomly reverse it, independently of the core break. This deletes no outside edge and charges exactly one half of core–outside edges on average. The total deletion bound is \(m^2-D/5+mb/2\), inside the target for \(b\ge5m/2\). The two estimates meet without any gap. The same argument works when at least half the edges have disjoint anchor pairs and the total contact count is at most \(21mb/20\): the earlier \(16m/5\) small-order bound overlaps the large-order threshold \(25m/8\). This admits some outsiders with more than two actual contact classes.

## 3. An all-orders regime without a disjoint-edge quota

Assume \(D\le m^2/100\), every outsider is weak, and the graph of the same-type and disjoint-type outside edges is bipartite. If all connected components of the **whole** outside graph have size at most \(6m/5\), there is again no bound on their total order \(b\). In fact the proof is shorter than the pooled estimate.

Every active graph is bipartite, so the break-dependent fair rule pays at most \(3/5\) per outside edge. Mantel gives a cost at most \(3b_C^2/20\) inside a component of size \(b_C\). Toward the core, each vertex costs at most \(m/5+8D/(5m)\le27m/125\). For a component of order at most \(6m/5\) the sum of these charges is at most \((27/125+9/50)mb_C=99mb_C/250<2mb_C/5\). Thus all components together cost at most \(2mb/5\) beyond the core term, and the target also has the nonnegative \(b^2/25\) term. The common random core break causes no interference: for each break the active completion can be optimized independently in every component.


## 4. Stability versions of both certificates

[Euler's expansion criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796931618289969) is quantitative even when the field bound is exceeded. With \(|\partial S|\ge d\min(|S|,|C\setminus S|)\) and \(H=\sum h_x\le0\), the extra gain in section 1 satisfies
\[
         \Gamma_C\le
         \max\!\left\{\sum_x(h_x-d)_+,\quad
                       H+\sum_x(-h_x-d)_+\right\}.
\]
For a small island use its own fields; for a large island use the fields of its small complement and add \(H\). This upper bound sees only the tails beyond expansion and certifies the no-wall regime when they vanish.

The all-order splice can also tolerate a nonbipartite full outside graph. Suppose the small-order theorem applies through \(b=y_0m\), the actual number of core–outside edges is at most \(\theta mb\), and the outside bipartization number is at most \(\eta b^2\). Optimally bipartize outside first and reverse the chosen outside colors by a fair coin independently of the core break. This gives large-order charge \(m^2-D/5+\theta mb/2+\eta b^2\). Thus if \(\eta<1/25\) and \(\theta/2-2/5\le y_0(1/25-\eta)\), the two ranges still overlap. In particular with a bipartite weak relevant graph, at least half of outside edges disjoint-type, \(D\le m^2/100\), and total contacts \(\le mb\), the all-order result survives outside bipartization number \(7b^2/800\), using \(y_0=16/5\). This does not require the outside graph itself to be bipartite.

## 5. A dimension-independent centered-cone control for Borsuk

This extends [Gauss's exact centered four-ball cell](gauss_borsuk_exact_virtual_simplex_cell_diameter_20261210.md), not his separate virtual-enclosure cutoff. Let \(d\ge2\), and cut the centered radius-\(R\) ball in \(\mathbb R^d\) into the \(d+1\) nearest-center cones of a centered regular simplex. Set \(k=\lfloor d/2\rfloor,\ell=\lceil d/2\rceil\). Every closed cell has exact squared diameter
\[
      2R^2\left(1+\sqrt{\frac{k\ell}{(k+1)(\ell+1)}}\right).
\]
In particular \(d=4\) gives \(10R^2/3\); for \(d=3\) the angular factor after the plus sign is \(1/\sqrt3\). At equality with squared diameter one, the fixed cone rule can fail on a diameter-one set even with arbitrary tie-breaking.

Here is the geometric reason for the balanced split. If \(v_0,\dots,v_d\) are the unit simplex vectors, each cone is generated by the \(d\) rays \(-v_j\) other than its designated index. In fact \(v_i-v_j\) pairs positively with \(-v_j\) and pairs to zero with each other cone generator, so the minimum-distance inequalities select precisely their nonnegative span. Distinct unit generators have inner product \(-1/d\).

In any pointed simplicial cone, a pair \((u,v)\) of unit vectors attaining a negative minimum cosine \(\rho>-1\) cannot have a common positive generator coefficient. If \(r\) were a common generator, the first variations under \(u+\epsilon r\) and \(v+\epsilon r\), followed by normalization, would give \(\langle r,v\rangle=\rho\langle r,u\rangle\) and \(\langle r,u\rangle=\rho\langle r,v\rangle\). Both are zero. Then \(u+\epsilon r,v-\epsilon r\) are still in the cone for small \(\epsilon\), and their cosine after normalization is \((\rho-\epsilon^2\|r\|^2)/(1+\epsilon^2\|r\|^2)<\rho\), a contradiction. Compactness on the unit sphere ensures attainment here.

For disjoint supports of sizes \(a,b\), the unnormalized inner product is minus the product of the coefficient totals divided by \(d\). Holding those totals fixed, equal coefficients on each support minimize the norms by Cauchy–Schwarz. The most negative available cosine is thus
\[
            -\sqrt{\frac{ab}{(d+1-a)(d+1-b)}}.
\]
Using all \(d\) rays only helps the ratio. At \(a+b=d\) the squared ratio is \(ab/(ab+d+1)\), maximized by the balanced split \(a=k,b=\ell\). The exact diameter follows by putting both extremal rays on the radius-\(R\) sphere. Their connecting segment has all generator coefficients positive at each interior point, hence those points have a unique nearest center. At the cutoff the open segment already has diameter one as a supremum, independent of tie-breaking.

## 6. Reading odd-cycle packing in the double-cover residual

In the field-free case of [Shannon's residual implication certificate](https://github.com/eliottcassidy2000/math/commit/6821290e6d2b95012b2007bd5cedd86c7d1d7f0c), an original odd cycle has a double-cover cycle of twice its length. Fix a vertex of the original cycle. Its two clone vertices split the lifted cycle into two edge-disjoint paths; each forces equality of the clone sides and thus contradicts their required inequality. Consequently any fractional odd-cycle edge packing \((\lambda_C)\), with \(\sum_{C\ni e}\lambda_C\le w_e\), gives two copies of its lower bound in the doubled residual objective. For each odd cycle use its two simultaneous witnesses with weight \(\lambda_C\); together they occupy each lifted edge of that cycle once, so capacity budgets remain valid even when original cycles share edges.

In particular on an arbitrary edge-weighted **cactus** (each edge belongs to at most one simple cycle), the residual obstruction certificate is exact: charge each odd cycle its minimum edge weight, using the two witnesses for that cycle. Their doubled bound matches deleting a cheapest edge on every odd cycle, leaving a bipartite graph. This result is limited to the field-free certificate (boundary pins can change the residual capacities and require the terminal construction). It is complementary to the odd-cycle-transversal algorithm above: when the active graph is cactus-shaped, the certificate can close the gap directly without branching.


### The virtual unit-ball rule also fails in every odd dimension from nine on

[Gauss's even-dimensional virtual-cell formula](https://app.slack.com/archives/C0CR5PHT4LR/p1796931710038889) gives diameter-one witnesses in the unit-ball intersection in each even dimension \(d_0\ge8\). They transfer to the next odd dimension without changing distance. Place the \(n=d_0+1\) old centers in their hyperplane with centroid at zero and add the new regular-simplex center at normal height squared \((n+1)/(2n)\). Gauss's equal-mass extremizers at squared ball radius \(a\) have old-plane squared norm \(a-(n-1)/(2n)-u/n\), in the notation of that formula. Their squared distance from the new center is \(a+(1-u)/n\), at most \(a\) when \(u\ge1\). For \(a=1\) the root equation has \(u>1\), since \(K=n+1\) and its left side at 1 is less than 3. Thus both extremizers lie in the new ball; so does their segment. The new center cannot be nearest to any point of the old hyperplane: its squared distance exceeds the mean squared distance to the old centers by \(1/n\). Therefore the old cell and its unique-interior-nearest property persist. If the old extremal distance exceeds one, restrict to a length-one subsegment inside the same old cell. This proves fixed virtual unit-ball nearest-center failure for **all dimensions \(d\ge8\)**, even and odd, without yet computing the exact odd-dimensional virtual cutoff. It does not contradict the centered-ball formula above, which partitions a different set.
## Archive transfers

- [Ferrers Smith recovery with one extra reservoir](https://github.com/eliottcassidy2000/math/commit/cae02d6fe5636b00d45bf78c76af8cebb83f88a5): the aggregate spectrum loses a parity direction unless the extra read is retained. Here the component sum predicts its preferred orientation, but only the cut-capacity profile detects an interior domain wall.
- [Prime-length Petersen rail balance](https://github.com/eliottcassidy2000/math/commit/158b6b7f09253619dd03f68bd4729da758c6a212): matching the two cyclic gains is necessary, and an exceptional first-level match need not persist. Here the ordinary bipartition is only the first match; terminal transport certifies whether it survives the field constraint without any wall.
- [Brouwer/Vitali equioscillation session](https://github.com/eliottcassidy2000/math/commit/5e0417912f708be1c3138f1c4f8beeb477f60cf0): the boundary can carry a different kind of witness from the bulk. Here the small-order proof uses correlated anchor choices, while the large-order proof holds the outside cut fixed; the overlap, rather than any claim that the same cut spans both regimes, closes the hypothesis range.
