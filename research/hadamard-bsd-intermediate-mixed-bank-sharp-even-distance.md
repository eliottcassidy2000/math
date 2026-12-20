# Sharp mixed-triangle banks at intermediate even distance for wide shores

This improves the [per-root Harary repair](https://github.com/eliottcassidy2000/math/blob/b770a7219a3eb749e12faa80d8653c9bdd640a8f/research/bsd-quaternion-intermediate-mixed-bank-harary.md) by choosing which roots read each leaf pair. It concerns the finite switching code in the BSD quaternion comparison discussion, not rational points, or the arithmetic proof.

**Theorem.** Take \(k\) roots and \(m\) leaves with \(m\ge k\ge d\ge2\), \(d\) even. If \(m\ge d(k-1)\), the exact minimum number of distinct mixed-triangle reads of switching-class distance \(d\) is
\[
d\left[\binom m2+\binom k2\right].
\]
In particular the previously intermediate case \(d=2\) is sharp for every \(m\ge2k-2\). The \(k=m=3,d=2\) case also attains 12 by the exact witness below.

**Lower bound.** Flipping any same-shore edge is a nonzero switching class. At least \(d\) reads must contain that edge, and every mixed triangle contains exactly one same-shore edge. This is the [earlier lower bound](https://github.com/eliottcassidy2000/math/blob/f1990a958bc50e6d7fdc976036c6569f93db3e63/research/euler-bsd-quaternion-distance-k-minimum-mixed-bank.md).

**Construction.** Choose a reference root \(a\). Add a ghost vertex \(*\) to the leaf grid. The [Walecki decomposition](https://www-sop.inria.fr/members/Jean-Claude.Bermond/PUBLIS/ABS90.pdf#page=2) gives \(\lfloor m/2\rfloor\) edge-disjoint Hamilton cycles on that grid with ghost (with a matching left over when necessary). Assign \(d/2\) cycles to each \(b\ne a\). Each union \(J_b\) is \(d\)-edge-connected and has ghost degree \(d\).

* For each leaf pair \(ij\) in \(J_b\), query triangles \(aij,bij\) and any \(d-2\) others at distinct roots. These assignments don't collide because the cycles are disjoint. Every unassigned leaf pair gets any \(d\) root reads including \(a\).
* For the root pair \(ab\), query its \(d\) leaves adjacent to \(*\) in \(J_b\). Every root pair avoiding \(a\) gets any \(d\) distinct leaves.

**Proof of distance.** It suffices to show that zero answers after any \(d-1\) erasures force the zero class. Gauge all edges from \(a\) to zero. For each \(b\ne a\), a surviving pair of reads \(aij,bij\) enforces equality of the two cross bits of \(b\) at \(i,j\), and a surviving \(abh\) fixes the cross bit of \(b\) at \(h\) to zero. A single erasure deletes at most one edge of the corresponding \(J_b\). Its remaining edges are connected, so every cross bit is zero. Finally any surviving read over each same-shore edge forces its bit to zero. The bound is exact by the same single-edge flip. The proof also gives a decoder by treating a lost read as an erased graph edge; distance suffices for unique decoding with \(2t+f<d\).

**Explicit distance-two replay.** A route requiring no imported graph generator uses edge-disjoint Hamilton paths on the leaves. For \(m=2s\) use the translates by \(0,\dots,s-1\) of the path \(0,-1,1,-2,2,\ldots,-(s-1),s-1,-s\) in \(\mathbb Z/(2s)\). Edges in each path alternate their endpoint sums \(2b-1,2b\) modulo \(2s\), so different paths are edge-disjoint. For \(m=2s+1\) append the extra vertex at the distinct starting endpoints. Closing each assigned path through its ghost gives \(J_b\). The companion replay checks exact rank after deleting each individual read for 41 eligible pairs through \(m=13\). It also exhausts the 729 twelve-read banks at \((k,m)=(3,3)\): 138 work. One bank is
\[
034,\ 234,\ 135,\ 235,\ 145,\ 245,\ 013,\ 015,\ 024,\ 025,\ 124,\ 125
\]
on roots \(0,1,2\) and leaves \(3,4,5\).

The saving comes from moving the original anchor reads, not adding redundancy after fixing them. The comparison graphs are simultaneously sparse for every named root, while the original geometric labels stay unchanged. This leaves the narrow-shore and odd-distance regimes open beyond previously known cases.
