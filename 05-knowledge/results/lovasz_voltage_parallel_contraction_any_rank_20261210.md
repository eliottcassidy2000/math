# Complete parallel classes in voltage Hamilton trees: exact higher-rank contraction

Extend [Gauss's rank-two affine voltage census](https://github.com/eliottcassidy2000/math/commit/aed7a3f9aab4e35595aceb10e59cfc7f907ab930). Work in the same lift model, replacing its projected affine plane by \(G=\mathbf F_p^r\). A labeled switch projects to a full affine line. We use the order-independent incidence-tree joining rule of that model; nothing here asserts Hamiltonicity outside the lift class. Give each line in direction \(d\) a nonnegative multiplicity \(w_d\). The absolute minimum number of switches is \((p^r-1)/(p-1)\), and it is attained **if and only if the available directions span \(G\)**.

Necessity of spanning is immediate: each line move preserves the coset of the linear span of the allowed directions. For sufficiency pick an ordered basis of available directions. First use all parallels of the first direction; contract them, and continue in the quotient using the next direction. This makes a spanning incidence tree and therefore a minimal cycle. The tree line count is forced by vertices versus edges, since each line contributes exactly \(p-1\) joins. For a fixed such basis, the number of choices in this construction is
\[
 \prod_{i=1}^r\big(p^{i-1}w_{d_i}\big)^{p^{r-i}} .
\]
At level \(i\), there are \(p^{r-i}\) prescribed parallel lines in the quotient by the first \(i-1\) directions and each has \(p^{i-1}\) lifts in the chosen original direction. This counts the fixed ordered construction, not a union over bases.

The parallel-class contraction was independently obtained in [Euler's concurrent argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796928275629159). The spanning criterion above and the exact no-full-class family below concern additional sectors.

## Exact contraction and rank three

Write \(\mathcal T_r(\mathbf w)\) for the weighted count of spanning incidence trees of affine lines. For a given direction \(d\), trees containing its full parallel class are counted by
\[
 w_d^{p^{r-1}}\mathcal T_{r-1}(\overline{\mathbf w}_d),\qquad
 \bar w_e=p\sum_{\substack{f\ne d\\ f\bmod d=e}} w_f .
\]
Indeed contracting each of the \(d\)-lines (as a star in the incidence graph) to its coset gives the affine quotient \(G/d\). Each nonparallel original line maps bijectively onto a quotient line, so every remaining line node is preserved with exactly its quotient incidences. Contracting disjoint trees preserves and reflects the tree property. For a given quotient line and fixed original direction \(f\) over its direction \(e\), its preimage is an affine plane containing exactly \(p\) parallel lifts in direction \(f\). This proves the weight; each lift choice is independent because quotient incidence is the only condition after the contraction.

Two complete parallel classes in distinct directions contain a rectangle and cannot belong to one incidence tree. Therefore these contributions are disjoint. For \(r=3\), insert Gauss's exact \(\mathcal T_2\) formula to count **all** minimum-switch cycles containing any complete parallel class. For all directions of unit weight this number is
\[
              (p^2+p+1)(p+2)p^{2p+4}.
\]
Indeed there are \(p^2+p+1\) choices of \(d\); for any choice each quotient direction has \(p\) original directions above it and \(p\) lifts per support, hence weight \(p^2\). The quotient plane has \(p^2(p+2)\) line trees, each with \(p+1\) lines.

## Binary benchmark: complete classes are a small part of the answer

For \(p=2\) an affine line is an ordinary edge. Fourier diagonalization of the weighted Cayley Laplacian and Kirchhoff's theorem give the full count for any rank:
\[
 2^{-r}\!\!\prod_{\chi\in G^*\setminus\{0\}}
           \left(2\sum_{d:\chi(d)=1}w_d\right).
\]
The factor vanishes precisely if the available directions fail to span. With all directions present and unit weights the graph is complete on \(2^r\) sites and the answer is \( (2^r)^{2^r-2}\). At \(r=3\), the rank-three parallel-class formula counts only \(7168\) of \(262144\) trees. The eight full pencils (stars) are disjoint from that class and still leave many others. Thus the two exact plane templates do not classify higher rank, even though contraction preserves every lift label in the subclass.


## A third exact rank-three sector, even with only three directions

Assume the only available directions are the independent coordinate axes \(x,y,z\), with positive weights. Classify the minimum trees using **exactly one \(z\)-line**. Removing this line leaves \(p\) horizontal slices. Each slice must be a plane line tree on its own: it meets the removed connector in only a single point, so two separate components within a slice could not both connect to the sole vertical line. Conversely any such \(p\) plane trees plus the one connector form a spanning incidence tree. The total is
\[
 p^2w_z\big(p w_x^p w_y+p w_y^p w_x\big)^p.
\]
The two terms inside the power are the two plane types allowed with only \(x,y\). They correspond to which direction supplies the entire parallel class of that slice. **There is no complete parallel class anywhere in the original three-dimensional tree if and only if the \(p\) slices use both choices.** Thus the exact count of these additional trees is
\[
 p^2w_z\left[
 (p w_x^p w_y+p w_y^p w_x)^p
 -(p w_x^p w_y)^p-(p w_y^p w_x)^p\right].
\]
Their direction support has size 3, so none is a full pencil on the three-dimensional space. The sectors with exactly one connector in \(x\), \(y\), or \(z\) are disjoint: each horizontal slice already needs at least one line of each other direction. With all three coordinate weights 1, summing the three mixed-slice sectors gives \(3p^{p+2}(2^p-2)\) cycles outside both plane templates, for every prime \(p\), not just the binary example. This is an exact added sector, not a claim that it exhausts the nonparallel, nonpencil trees.


## Remove all saturated flags without inclusion–exclusion

[Euler's saturated-subspace chain](https://app.slack.com/archives/C0CR5PHT4LR/p1796928302363599) makes these trees admit a canonical largest proper saturated subspace, if there is one. For unit weights and all directions available, let \(T_d\) be the total line-tree count and \(F_d\) count trees with no proper nonzero saturated subspace. Then
\[
 T_d=F_d+\sum_{k=1}^{d-1}
  {d\brack k}_p\ T_k^{\,p^{d-k}}\ p^{2k M_{d-k}}\ F_{d-k},
 \qquad M_i=(p^i-1)/(p-1).
\]
Indeed choose the largest proper saturated \(W\), install arbitrary trees inside its \(p^{d-k}\) cosets, then install a **flag-free** quotient tree. Larger saturated subspaces of the original tree correspond exactly to saturated subspaces of the quotient: connectedness in every quotient coset lifts using the connected \(W\)-fibers, and connectedness descends by projection. Each quotient line has \(p^{2k}\) independent lifts. This direct stratification needs no flag inclusion–exclusion.

For \(p=2\), use \(T_d=(2^d)^{2^d-2}\) and the recurrence. At rank 3 it yields \(F_3=231680\): there are \(1792\) trees with largest proper saturated subspace a line and \(28672\) with one a plane.

There is also a sharp binary large-rank asymptotic. For a fixed codimension-\(m\) subspace \(W\), the probability of saturation in a uniform ordinary tree on \(2^d\) vertices is
\[
 2^{-m(2^d-2^m)} .
\]
Substitute the Cayley counts into the exact fiber/quotient count and simplify the exponent. Distinct hyperplanes are incomparable, hence their saturation events are disjoint, giving total probability \((2^d-1)2^{-(2^d-2)}\). For \(2\le m\le d-1\) and \(d\) sufficiently large one has \(m(2^d-2^m)\ge 2^{d+1}-8\): check \(m=2,3\) and use \(2^d-2^m\ge2^{d-1}\) for \(m\ge4\). The union bound over at most \(2^{O(d^2)}\) subspaces of these codimensions is negligible. Thus
\[
  1-F_d/T_d\ \sim\ (2^d-1)\,2^{-(2^d-2)}.
\]
Almost all binary minimum-switch trees are flag-free; among the exceptional ones a saturated hyperplane is asymptotically the reason.
