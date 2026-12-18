# Each critical omission bank hides at most one switching bit

Use the [two critical geometries at n=3q](./tournament-triangle-critical-threshold-two-obstructions.md). For any omission bank of maximum edge omission degree q, the kernel of its retained triangle read on switching classes has F₂-dimension at most one. In fact every failing bank is exactly one of the two classified syndromes plus an **arbitrary** set of extra triples lying entirely inside individual shores. Different syndromes never give the same bad bank.

Suppose the bank contains one nonzero syndrome S. In either geometric type its active pair degrees are exactly q between shores and zero within a shore. Hence every extra omitted triangle must have all three pairs inside shores, i.e. lie in one shore. Conversely all such extras are independent choices: a pair inside a shore is in at most q−2 such triples. This proves the description relative to one witness.

To prove uniqueness, suppose T is another nonzero syndrome inside the same bank. Any T-triangle not in S must be inside a single S shore. If T has an active pair inside an S shore, all q of its T-triangles through that pair must therefore lie entirely in the same S shore. There are at most q−2 such third vertices, impossible. Thus T has no active pair inside an S shore and no extra T-triangle is possible. So T⊆S; interchanging the roles gives equality. Since switching-class syndromes are injective on the full triangle set, exactly one nonzero class is then hidden.

## Exact number of bad banks on labeled vertices

The count is

    n!/(6(q!)³) · 2^[3 binom(q,3)]
    + 1_(q even) · n!/(60((q/2)!)⁶) · 2^[6 binom(q/2,3)].

The three equal shores are unordered. In the second geometry, the six-point design has stabilizer of order 60: by the [pentagon-link proof](./project-zeros-unpaired-simplex-design-tetrahedron-projective-plane.md) there are 12 labeled designs (one per undirected pentagon on the other five points of a fixed marked site), all in one S₆ orbit. Shores are recovered from inactive pairs, so these quotients count distinct labeled syndromes. The independent interior extras give the powers of two, and uniqueness makes the displayed sum disjoint. The smallest bad bank has q³ omitted triangles and is always tripartite (the projective alternative uses 10(q/2)³). For n=6, q=2, this gives 15 banks with eight omissions and 12 with ten, agreeing with complete enumeration of the 2^10 anchored charts.

Thus the zero-distance statement at the threshold is precise: this omission budget can lose one global switching bit, but it cannot lose two.
