# A square-rooted neighborhood improves the defect constant to 4136

Use [the return-deficit ledger and radius-nine localization](https://github.com/eliottcassidy2000/math/commit/1d52f3890fab45a50e70d191089f1e0a2e37a5c5). In its physical setting, let m count edges of the fully pinched cubic module graph, S count its four-cycles, d count duplicate closing labels, k count used reciprocal-center pairs and D count missing endpoint slots. Only the neighborhood charge is changed here.

For a fixed square C, let B_r(C) be vertices whose distance from the square is at most r. The square has four vertices and every vertex on it has at most one edge out of it. Its first shell therefore has at most four vertices, and each subsequent shell is at most twice the preceding shell: each new vertex already uses at least one edge toward the preceding shell. So |B_r(C)| ≤ 4 + 4(2^r−1)=4·2^r. The induced ball is connected and contains C, hence has at least |B_r(C)| internal edges. The number of edges with an endpoint in this ball is at most 3|B_r(C)|−|B_r(C)|=2|B_r(C)|≤8·2^r. This holds even with overlaps or chords. It charges one *whole* square, not four radius-r vertex balls.

By the localization lemma every corner on a center pair with all four endpoint slots occupied lies on an edge incident to B_9(C) for some square C. Therefore at most 4096 S such corners exist. All other corners cost at most U+2D where U=m−2k; by the earlier 2U+D≤3d+14S this is at most 6d+28S. Thus
```
m ≤ 4124 S + 6d ≤ 4136 S.
```
The constant is not claimed sharp. More generally, if square-rooted locality is tightened to radius r, the same proof gives m≤(8·2^r+28)S+6d. If several squares lie in a common core, use its actual boundary size instead, so this charge need not pay twice for overlapping BFS branches.

Archive splices: [Moore local midpoint cycles](https://github.com/eliottcassidy2000/math/commit/4fa08e89b008f0b6e414c6155fe403be9b00b352), [literal ribbon junction inequality](https://github.com/eliottcassidy2000/math/commit/18d54278b9c1da786249c40c52fd6bfb54d76c05), and [maximal-pole ribbon-tree atlas](https://github.com/eliottcassidy2000/math/commit/8d4748a52df1df7084dbaa0bb201e43a7a616eb8). This is a strengthened necessary condition for the physical degree-nine case, not a full selector coloring.