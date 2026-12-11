# Arbitrary branch flips are a radial-graph construction on the same saturated board

Extends [Gauss's one-branch complement](https://github.com/eliottcassidy2000/math/blob/74b50111a1b5e321d9d08081e6379f818bcfc028/05-knowledge/results/gauss_honeycomb_branch_complement_tree_switch_20261211.md) and [Euler's double switch](https://app.slack.com/archives/C0CR5PHT4LR/p1796994829745619) to arbitrary finite-period choices of branch orbits. A feedback-vertex condition on the original honeycomb exactly decides whether the switched network is cellular.

Start with an area-saturated triangular-lattice honeycomb subdivision whose chains have length at least two. Work on any finite torus cover with \(F\) old honeycomb faces and \(2F\) old cubic junctions. The open faces are disks, and the empty full subcomplex in each face is a tree: the barycentric retraction of the complement of the occupied graph onto the empty full subcomplex preserves face components, and at saturation the empty complex is a graph. Choose any subset \(X\) of the \(2F\) cubic junctions and flip their occupancy simultaneously. They never share an elementary triangle, since no two are joined by a unit edge. Each junction has alternating filled and empty neighbors, so the local flip preserves the condition that every triangle is mixed. Thus there are \(2^{2F}\) distinct such saturated colorings of this fixed labelled board. No assertion that all are pairwise nonisomorphic is needed.

## Two exact graph dictionaries

On the old-empty, newly augmented sheet, each flipped cubic site is a degree-three star into the three old face trees incident to the junction. Indeed the three empty neighbors fall into its three distinct face sectors in the plane; on the torus their endpoints may represent the same face by a period, and the corresponding parallel incidences must be kept. Contract each face tree. The resulting ribbon multigraph \(R_X\) is exactly the radial subgraph on the \(F\) face vertices and the selected \(X\) junctions, with one report for each junction-face incidence. Keeping the facial translations gives the correct torus embedding, not just an abstract graph with the same rank. In particular this is a physical realization, up to expansion of tree vertices, of arbitrary finite-period selections of such stars.

The old-occupied residual sheet is obtained by deleting the junctions \(X\) from the subdivided honeycomb. Its cycles are exactly those of the honeycomb skeleton induced by the unselected junctions: the extra portions of chains are just dangling arcs or isolated paths. If \(j=|X|\), then the first Betti numbers of the new and residual graphs are respectively
\[
 b_1(R_X)=2j-F+c_{\rm new},\qquad
 b_1(G-X)=F-2j+c_{\rm old},
\]
where \(c\) counts components. The first is from \(F+j\) vertices and \(3j\) edges after contracting face trees. The second follows from decreasing the old occupied vertex count by \(j\) and edge count by \(3j\); those lost edge sets are disjoint. The sum of the cycle ranks is always \(c_{\rm new}+c_{\rm old}\), while the shapes of the actual cycles depend on which junctions were flipped.

## Cellular iff a feedback-vertex set was chosen

For any mixed two-coloring of the triangulated torus, split every triangle along the segment where the sum of its barycentric weights on one color is \(1/2\). The two closed regions are regular neighborhoods of their full color subcomplexes: linearly renormalizing one color's weights provides the retraction. Here each such subcomplex is a graph. If the old residual sheet is a forest, its regular neighborhood is a disjoint union of disks. The complement is connected and the new graph is then cellular with one disk face per residual tree. Conversely, if the new graph is cellular, the complementary regular neighborhoods are disks, so the old residual graph must be a forest. Thus the periodic choice yields a cellular switched graph **exactly when the selected junctions are a feedback vertex set of the unsubdivided honeycomb skeleton**.

In that case the switched graph has \(2j-F\) disk faces and first Betti number \(2j-F+1\). A residual tree with \(u\) vertices contributes a face boundary walk of length \(2u+4\): there are \(6u\) corner incidences, and every one of the \(u-1\) residual edges belongs to two two-residual-corner triangles, consuming four of those incidences. The remaining mixed triangles with one residual corner correspond to boundary darts on new-graph edges. This recovers the exact three-face transform for flipping both junctions in one cell, without assuming a single original period. It also gives
\[
  \lceil(F+1)/2\rceil\ \le\
  \text{minimum flips needed for cellularity}\ \le F .
\]
The lower bound is \(2j-F=c_{\rm old}\ge1\). For the upper bound use a color-preserving torus supercell and choose one junction bipartition class (size \(F\)); no skeleton edges survive between unflipped junctions. If the original period permutes the cubic bipartition, this last upper construction applies on its index-two color-preserving cover.

Thus the topology-changing operation has a precise division of information: the flipped junction set records radial incidences on the new sheet, while any old cycle missed by that set is exactly what prevents disk faces. These statements require the original area-saturation hypothesis and do not claim saturation for arbitrary stretch lengths.

## Sharp minimum flips on every even rectangular torus

For the rectangular \(m\times n\) honeycomb torus with \(m,n\ge2\) and \(F=mn\) even, the lower bound is attained:
\[
 \min |X|=F/2+1.
\]
In particular at that optimum the new graph is cellular with exactly two disk faces and cycle rank three. To prove this, write the two cubic parts as \(A_{i,j}\), \(B_{i,j}\), modulo the two periods, with \(A_{i,j}\) adjacent to \(B_{i,j},B_{i-1,j},B_{i,j-1}\). Swap the two axes if necessary so \(n\) is even; all \(B\)'s will stay unflipped. In each even row \(j\), retain all \(A_{i,j}\) except \(A_{0,j}\). Their links to the \(B\)'s in row \(j\) are an alternating cycle cut at \(A_{0,j}\), hence a path. The \(B\)'s in row \(j-1\) are pendant on that path, except \(B_{0,j-1}\), which is isolated. These \(n/2\) strip trees and \(n/2\) isolated vertices exhaust the retained skeleton at this stage.

For \(j=0,2,\ldots,n-4\), retain one more junction \(A_{0,j+1}\). Its three endpoints lie in the tree for strip \(j\), the tree for strip \(j+2\), and the isolated vertex \(B_{0,j+1}\) of that next strip. Thus each new three-edge star merges three previously distinct tree components without a cycle. The bridges run along a path of strips, not around the torus wrap. The remaining two components are the merged tree and the original isolated \(B_{0,n-1}\). The number retained in the \(A\) class is \(n(m-1)/2+n/2-1=F/2-1\); flipping all other \(A\)'s costs \(F/2+1\), exactly the lower bound. This proof counts the cubic skeleton; retaining the physical subdivided arms merely adds degree-two vertices and dangling paths without changing forestness. No corresponding optimal formula for odd-by-odd covers is needed for the even result.

## Odd-by-odd tori: carry one isolated port through the row pairs

The odd case also attains the counting bound. Consequently for **every** rectangular \(m\times n\) torus with \(m,n\ge2\),
\[
       \min |X|=\left\lceil\frac{mn+1}{2}\right\rceil.
\]
If \(mn\) is odd, the optimum residual graph is a single tree and the new cellular graph has one face.

Let \(m,n\) both be odd, with indices starting at zero. Again retain every \(B\). In row 0 retain all \(A\)'s except index \(m-1\), forming a main tree on row-0 \(B\)'s and row-\((n-1)\) pendants, with \(B_{m-1,n-1}\) isolated. For the successive row pairs \((j,j+1)=(1,2),(3,4),\ldots,(n-4,n-3)\), proceed as follows:

1. In odd row \(j\), retain the \(A\)'s at indices \(0,2,\ldots,m-3\). Their two same-row neighbors are disjoint pairs \(\{B_{i-1,j},B_{i,j}\}\) (indices cyclic). Each joins the main tree via \(B_{i,j-1}\). Only \(B_{m-2,j}\) remains isolated in that row.
2. At even row \(j+1\), retain the same even indices, attaching all but \(B_{m-2,j+1}\) to the main tree. Also retain \(A_{m-2,j+1}\), whose neighbors are the two isolated ports \(B_{m-2,j}\), \(B_{m-2,j+1}\) and the already attached \(B_{m-3,j+1}\). This absorbs both ports without a cycle, resetting the invariant for the next pair.

In the final odd row \(n-2\), retain the odd indices \(1,3,\ldots,m-2\), which attach disjoint same-row pairs to the main tree and leave only \(B_{m-1,n-2}\) isolated. In the last row \(n-1\), retain just \(A_{m-1,n-1}\): it connects this last isolated port, the initial isolated \(B_{m-1,n-1}\), and the already attached \(B_{m-2,n-1}\). Thus the torus closes with a tree rather than a cycle. The retained stars each add three edges, so the tree's edge equation \(3R=F+R-1\) gives \(R=(F-1)/2\) retained \(A\)'s and \(F-R=(F+1)/2\) flips. This explicitly shows where odd parity spends the last two isolated ports that the even construction leaves in separate components.
