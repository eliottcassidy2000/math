# Forest guards keep sheet counts within one; each feedback vertex can double the discrepancy

[The guarded conic moves](https://github.com/eliottcassidy2000/math/blob/54039b08648f29cd42ec19f12b914baaaed0b003/research/eight-plane-determinant-ferrers-guarded-carry-intersections.md) allow four placements at each named root: unchanged or one of three nonzero relative signs. [Shannon's conditional balance](https://app.slack.com/archives/C0CR5PHT4LR/p1797363179058819) treats the path guard after arbitrary pins. Replace the path by an arbitrary **conflict graph** G on the named orbits and allow moving any independent set. The following sharp bound measures exactly what cycles can cost. On the fixed sextic this restricts the same twelve-orbit deformation family; larger graphs are a symbolic extension of the guarded address model.

## An exact signed count for every guard graph and every legal pinning

Write I_G(x)=Σ_S x^|S| over independent sets. The sum of the three nonzero colors has value −1 under *every* nontrivial character of F₂², while it has value 3 under the trivial character. Thus, after deleting pinned positions and their unpinned neighbors at every pinned move, let H be the free induced graph. The pinned colors just translate the address. At the translated zero and the other three addresses the numbers of completions are respectively
```
[I_H(3)+3I_H(−1)]/4,  [I_H(3)−I_H(−1)]/4.
```
The maximum count difference is exactly |I_H(−1)|. This compares actual relative lift labels in the marked test family, not counts of curves on the pinned determinant surface.

If H has an isolated vertex, I_H(−1)=0. If u is a leaf with neighbor v, split at v: the branch excluding v has isolated u, so
```
I_H(−1)=−I_(H−N[v])(−1).
```
Forest reduction by these two rules ends at zero or at the empty graph. Hence every legal pinning of any forest leaves the four completion counts within one. Equality of all counts can be tested by pruning actual named branches, without listing the completions. This includes branched trees, not merely a succession of linear Ferrers stripes.

For a cycle C_m, m≥3, the answer I_(C_m)(−1)=2cos(mπ/3) follows from the trace of the two-state transfer matrix [[1,−1],[1,0]], whose eigenvalues are primitive sixth roots. The counts on an unpinned cycle are never exactly equal; they differ by two precisely when m is divisible by three, and by one otherwise. Disjoint guards multiply the signed discrepancy before taking its absolute value. In particular the C₅ test and C₃ test are genuinely different sheets even though both guards have maximum degree two. The four-vertex complete guard gives I(−1)=−3 and counts 1,4,4,4, rather than the path balance.

## Sharp worst-case bound by feedback

The numerical bound on I(−1) is Engström’s; the elementary split below is from [Levit–Mandrescu](https://arxiv.org/abs/0905.3487). The marked sheet interpretation and comparison under pins use the exact Fourier read above. If deleting k vertices leaves a forest, then |I_H(−1)|≤2^k. Delete a vertex v in such a set and use the unweighted independence split
```
I_H(−1)=I_(H−v)(−1)−I_(H−N[v])(−1).
```
Both residual graphs have feedback vertex number at most k−1, giving the induction starting from the forest bound. Legal pinning only passes to an induced subgraph, so it cannot increase the bound. Disjoint triangles attain 2^k on an explicit guard with minimum feedback set size k, and each triangle can be replaced by any cycle whose length is divisible by three. The graph's cycle-space dimension is therefore not the only usable parameter: a high-valence vertex can simultaneously suppress many cycles when deleted.

The useful bridge to the earlier [guarded Zeckendorf seam](https://github.com/eliottcassidy2000/math/blob/999bdb2143261fe24be08d259e186205524ac282/05-knowledge/results/curried_euler_zeckendorf_seam_20261209.md) is to carry a *signed* boundary evaluation instead of a single unsigned completion total. The [coordinate-cover cycle register](https://app.slack.com/archives/C0CR5PHT4LR/p1797362340841179) is a different object: it is homology of the actual rational sections, whereas G here is a restriction we choose on root placements. None of these statements assumes that prime-gap words obey an independent-set law.

## Exact hereditary balance criterion, stronger than forest guards

The guard has every relative completion count within one of every other count **under every legal pinning** if and only if it has no induced cycle of length divisible by three. For sufficiency, a residual free graph is induced, so apply [Chudnovsky–Scott–Seymour–Spirkl’s alternating-independent-set theorem](https://arxiv.org/abs/1810.00065) to I_H(−1). Conversely pin every vertex outside an induced 3-divisible cycle to **unchanged**; this is legal and makes the remaining free graph exactly that cycle, with imbalance two. This is the exact test on the persistent guard, not just an upper bound for its unpinned count.

More generally if k vertices hit all induced cycles of length divisible by three, the maximum discrepancy after any legal pinning is at most 2^k. This is the [Cutler–Kahl–Zielonka refinement](https://arxiv.org/abs/2409.14576) applied to the free graph (or the same delete/closed-neighborhood split starting from the ternary-graph theorem). Disjoint 3-divisible cycles show sharpness already in the geometric root bank when the lengths fit within twelve.
