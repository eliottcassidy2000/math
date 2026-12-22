# Every closed singleton rail is reducible: cyclic order repairs all rim triangles

This closes the remaining arbitrary-length **closed** rail case in [Gauss's singleton recursion and short-cycle reduction](https://github.com/eliottcassidy2000/math/commit/0c19c43d3e772ccbdbcd3a9f8a336593f0bb6d85). The proof uses its precise unsigned chart hypotheses, not just four common neighbors or a generic odd wheel.

**Theorem.** Suppose a set S of degree-nine singleton-chart centers consists of vertex-disjoint directed cycles of the intrinsic rail, with every center's chosen predecessor and successor as in Gauss's chart. Then every legal red/blue triangle coloring of the exterior G−S extends across S, for every cycle length and any additional internal chords allowed by the charts. No restriction on rim-containing triangles is needed.

## Extension

Write A_h and B_h for the two shores of the h-link after removing its predecessor and successor, as in the original chart. Freeze the exterior edge colors. At every center h color each exterior spoke to A_h with 0 and each exterior spoke to B_h with 1. This satisfies every triangle with exactly one center. Every rail edge h→h' is colored 1: all its common exterior neighbors lie in A at h', hence at that endpoint their spokes are 0. For any chord uv, neither edge direction is a chosen rail. If u and v classify one another as A–A, color it 0; if B–B, color it 1. If the types differ, common exterior spoke colors differ, so the chord is free. These statements are precisely the exterior verification in Gauss's earlier proof.

Orient every free chord from its A-end to its B-end. Choose a total ordering of S obtained by listing the vertices of each directed rail cycle in its cyclic order, then concatenating these disjoint blocks. Color a free chord 0 if its orientation is forward in this total order, 1 if backward.

A center triangle with no rail edges is handled as in Gauss: at each vertex its other two vertices are opposite types. Either the triangle has an A–A and a B–B edge, already receiving 0 and 1, or all three edges are free and their orientations form a directed 3-cycle. A total order makes a directed 3-cycle contain both a forward and a backward edge.

Two chosen rail edges cannot lie in one triangle: they would meet at a center with its predecessor and successor adjacent, prohibited by the chart. It remains to examine a triangle on exactly one rail i→j and a third center k. Since i is j's predecessor, k lies in A_j. At k, the centers i,j are opposite types (neither is k's predecessor or successor in this triangle), by the bipartite reduced link at k.

* If k classifies j as A, then jk is A–A and gets 0. Done.
* Otherwise k classifies j as B and i as A. If i classifies k as A then ik is A–A and gets 0. Done.
* Otherwise BOTH chords are free. Their orientations are j→k and k→i, respectively. To have all three triangle edges color 1, both free edges would have to go backward, which means i<k<j in the chosen total order.

The last possibility is impossible: every rail i→j is either between consecutive vertices of the same listed block or is its backward wrap edge. In the first case no vertex lies strictly between i,j, and in the second i>j. Thus every rail triangle also has a zero edge, completing the extension. All triangles with two centers and one exterior vertex were already checked in the exterior verification.

Consequently **no closed collection of complete singleton rails can be a minimal selector obstruction, of any length**. In particular if every center reached by recursive singleton transfer is again a valid singleton chart and the process continues forever in a finite host, it must eventually repeat a center and enter a closed rail cycle, which can be deleted and reinserted by this theorem. The further task is to prove that each actual failing transfer continues as a singleton rail in the original central-triangle setting, or repair its non-singleton escape. We do not assert that continuation, nor general #151.

## Archive paths

* [Toda tree gauge and chord holonomy](https://github.com/eliottcassidy2000/math/commit/a3ba4157de135e72878977d99f8900081465bbe6): fix one common spanning order before testing chords. The present order is specifically chosen with each rail cycle as a block so the remaining chord tests become automatic.
* [Reciprocal staircase terminal cut](https://github.com/eliottcassidy2000/math/commit/00ad561d55c0532ff23215011e682a30ae2db7a2): keep a marked adjacent pair instead of treating all pair distances as independent variables. Here the absence of an intervening site is exactly the missing condition for the two backward chord failures.
* [Sierpiński interval path counts](https://github.com/eliottcassidy2000/math/commit/f961a47a060a6c6081334a64281088f1388e775b): a global ordered carrier retains which neighboring positions may be reached, rather than only aggregate path counts. The rail wrap is an explicit exceptional address that is harmless because its order is reversed.

The useful transfer is a global ordering chosen from the recursive physical data, not separate optimizations of each exterior link. Thus the local decoder has a coherent global section on the entire closed singleton subsystem. This is a real #151 reduction, but not an absolute shtuka construction or unrestricted Erdős proof.
