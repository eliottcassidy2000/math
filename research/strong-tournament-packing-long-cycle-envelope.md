# Long cycles force an exponential deficit in the strong packing envelope

Let T be a strongly connected tournament on n physical vertices. Let \(a_j\) count packs of j vertex-disjoint actual directed odd cycles, \(N=a_1\), and \(d\ge2\) be the packing degree. Write \(E_j(M,d)\) for the j-th elementary symmetric polynomial of the d balanced integer part sizes summing to M, and \(B(M,d;z)=\sum_jE_j(M,d)z^j\). The [width/depth envelope](https://github.com/eliottcassidy2000/each-problem/commit/3140efeeb27714f96dd8ed230d56c401d9635c01) gives \(I_T(z)\le B(N,d;z)\). The following strengthens it coefficient by coefficient.

For \(2\le j\le d\), put
\[
 L_j(n)=\sum_{\substack{0\le s<3(j-1)\\n-s\ {\rm odd}}}(s+1).
\]
Then
\[
 a_j\le E_j(N-L_j(n),d).
\]
Therefore at every positive z the total deficit is at least
\[
 B(N,d;z)-I_T(z)\ \ge\
 z^2(d-1)(1+z)^{d-2}
 +z^3(d-1)(d-2)(1+z)^{d-3}.
\]
At z=2 this is \(4(d-1)(2d-1)3^{d-3}\). The coefficientwise bound keeps the n-parity and N/d data dropped in this simpler uniform consequence. The bounds are not claimed sharp among strong tournaments.

## Proof

An odd cycle longer than \(n-3(j-1)\) cannot occur in any j-pack: the other \(j-1\) cycles need at least three sites each. Delete all such odd cycles as vertices of the compatibility graph. This does not change \(a_j\), or the maximum clique size d, since it does not delete any member of a d-pack.

A strong tournament on n vertices has at least \(n-k+1\) actual directed cycles of each length \(3\le k\le n\). This follows by induction from [Moon's vertex-pancyclic theorem](https://www.math.ucdavis.edu/~saito/data/digraphs/bang-jensen-gutin_digraph-book.pdf#page=37): a strong induced \((n-1)\)-set exists by taking the support of an \((n-1)\)-cycle, and the omitted vertex belongs to an additional k-cycle. The lower count starts with the Hamilton cycle at n=k. For self-containment the pancyclic growth step is short: any specified vertex is in a triangle, since without an arc from its out-neighbors to its in-neighbors it cannot be reached from its out-neighbors. Grow a cycle containing the vertex by inserting a mixed outside vertex at a transition. If no mixed vertex exists, strong connectivity forces an arc from an outside vertex dominated by the entire cycle to one dominating the entire cycle. Use these two vertices and a consecutive path omitting one nonmarked old vertex; this grows the length by one. Thus at least \(L_j(n)\) cycles have been removed from the graph of j-pack-eligible cycles. Apply the clique coefficient envelope to the remainder.

Each one-vertex increase in the balanced d-partite envelope increments \(E_j(M,d)\) by \(E_{j-1}\) of the other d−1 part sizes at that step. Those parts are all nonempty because \(N-L_j(n)\ge d\), so the increment is at least \(\binom{d-1}{j-1}\). Also \(L_j(n)\ge(j-1)^2\), since there are at least \(j-1\) terms of one parity and their positive weights are at least \(1,3,\ldots,2j-3\). Sum the weighted binomial second moment to obtain the uniform bound.

## The sharper isolated-cycle rung

For j=2, the removed cycles are actually isolated in the compatibility graph. There are at least \(s=2\) if n is even and \(s=4\) if n is odd, from lengths \(n-1\), or \(n-2\) and n respectively. Removing exactly s such cycles changes the full polynomial by exactly \(sz\), not just the second coefficient. Thus also
\[
 I_T(z)\le B(N-s,d;z)+sz,\qquad
 B(N,d;z)-I_T(z)\ge sz\left[(1+z\lfloor (N-s)/d\rfloor)^{d-1}-1\right].
\]
This uses the archive's literal [universal-cycle register](https://github.com/eliottcassidy2000/math/blob/46fc62909aa3de7229ae18e9116c0818e3ee8fa7/05-knowledge/results/chanpak_odd_cycle_size_fibres_20261209/README.md) at j=2 and extends it to a hierarchy of cycle lengths excluded at each pack depth. The [early Ω transition census](https://github.com/eliottcassidy2000/math/blob/46fc62909aa3de7229ae18e9116c0818e3ee8fa7/05-knowledge/results/omega_packing_synthesis.md) separates actual cycles from supports; the [triangle-budget repair](https://github.com/eliottcassidy2000/math/blob/46fc62909aa3de7229ae18e9116c0818e3ee8fa7/05-knowledge/results/triangular_backbone_chanpak_20261116/CORE.md) likewise tracks the residual physical sites. These inequalities do not settle which Hamilton counts are attainable.
