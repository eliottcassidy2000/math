# The seven-symbol common-cut menu needs 38 coordinates even with repeats

[Weil's 38–49 bracket](https://github.com/eliottcassidy2000/math/blob/36a7319aaf0a4e500c4073c4984a414bc9d6e424/research/weil-septenary-anchored-rainbow-38-to-49.md) assumed balanced coordinates, so each could be completed to a permutation. The same bracket holds for arbitrary coordinates with the same common rainbow cut. Moreover, any 38-coordinate solution has at most three unbalanced coordinates. This is an exact menu bound, not a prime realization.

Let A be the seven anchor sites, named by their coordinate symbols, and B the six other sites. A coordinate corresponds to an arbitrary map f:B→A; do not assume it injective. Every triple D⊂B has to be mapped bijectively onto every triple U⊂A in some coordinate, by taking that swap of the anchor.

Fix a named target pair V⊂A. On K₆ with vertex set B, put edge weight m_e equal to the number of coordinates taking the two endpoints of e bijectively onto V. Every source triangle D must have edge-weight sum at least five: the five target triples containing V need distinct coordinates, and each such successful coordinate contributes to exactly one edge of D. Further contributions that fail to hit a target triple do not hurt the inequality.

Write M for the total edge weight and d_i for the degree at vertex i. The twenty triangle inequalities each count an edge four times, giving M≥25. Summing over the ten triangles through i gives 3d_i+M≥50. If M=25, all six degrees are at least 9, a contradiction.

For M=26 write the nonnegative triangle surplus as s_D=Σ_{e⊂D}m_e−5. Its total is 4, and its degree at i is 3d_i−24. Thus four vertices have d=9 and surplus degree 3; the other two have d=8 and surplus degree 0. No surplus triangle can touch either degree-8 vertex. For an edge ij between a degree-8 and a degree-9 vertex the sum of triangle surpluses through ij is
```
2m_ij+d_i+d_j−20 = 2m_ij−3.
```
It has to vanish, impossible over the integers. Hence M≥27 for each fixed V. The local bound is sharp: weight 1 on a perfect matching and 2 on all other edges.

Summing over the 21 choices of V requires at least 567 weighted pair maps. A coordinate supplies at most 15, and loses one for every equal-symbol pair inside B. Consequently width is at least 38. At width 38 there are at most 570−567=3 collisions, counted with multiplicity across all coordinates; in particular at most three coordinates fail to be balanced. Also at least 18 of the 21 target-pair multigraphs meet the local bound exactly. Weil's verified 49-permutation construction supplies the upper bound without any change.

This uses the same named-part strategy as [Cauchy's anchored shell](https://github.com/eliottcassidy2000/math/blob/2a8018e18c1f6037294d81ac1bff94d0de5d9805/research/cauchy-rainbow-menu-anchored-widths-three-four-five.md) and [the marked calendar of circular-order triangles](https://github.com/eliottcassidy2000/math/blob/d562cd0fb95175defae6c66c4109bf0bac1f163b/research/carousel-fixed-unanchored-triangle-budget-seven-names.md). The transfer is through a triangle incidence operator on a *named pair*, not through the global cut total. The common-cut assumption is still essential to this proof.
