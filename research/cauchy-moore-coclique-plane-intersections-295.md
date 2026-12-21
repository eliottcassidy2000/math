# Closest Moore-57 coclique neighbors always meet in exactly 295 vertices

**Conditional on the graph and relevant cocliques existing.** Fix a maximum coclique C of size 400, and use [the equivalence between its closest companions and its nontrivial shell perfect codes](https://github.com/eliottcassidy2000/math/blob/f32b9c7b0128ad686396bc13884578a14e0c8e0a/research/hadamard-moore-coclique-perfect-code-plane.md). For a plane P inside the 2-(400,8,1) design on C, write D_P for its 57 block vertices. Write C_P=(C−P)∪D_P. Every exterior vertex of C_P has exactly 8 neighbors in it (Hoffman equality).

Take another plane Q. Let b be any one of its lines, and use the same name for the exterior block vertex. If b belongs to D_P, its 8 points are in P. Otherwise the perfect-code property of D_P gives exactly one shell neighbor of b in D_P. The b vertex has 8 neighbors in C, precisely the corresponding block. Since b is outside C_P, its total neighbor count in C_P is
```
8 − |b∩P| + 1 = 8.
```
Thus every Q-line not also a P-line meets P in **exactly one point**. This uses the actual graph perfect-code property, not just the design intersection bound.

The intersection of distinct planes is empty, a point, or a full line. Indeed the line of any two common points is the same full 8-point ambient block in both by the Steiner axiom. If another common point lay off that line, the eight lines joining it to the full line would all be common and exhaust 57 points. If the planes share no line, the one-point hitting rule applied to all 57 Q-lines gives 57=8|P∩Q|, impossible. Hence they share one line, and D_P and D_Q share exactly its one block vertex. Therefore
```
|C_P∩C_Q| = 400−(57+57−8)+1 = 295.
```

## Consequences

The graph whose vertices are maximum cocliques and whose edges mean 343-point intersection has no triangles. All pairs of distinct neighbors of any vertex are at exactly symmetric-difference distance 210. The swap vectors 1_(C_P)−1_C have squared norm 114, and any two distinct ones have inner product 9; the centered swaps form a regular simplex. There are at most 400 neighbors: at most eight planes through any one block because their 49-point complements of that block are disjoint in the 392 remaining sites. Count incidences of planes with design blocks, using 2,850 total blocks and 57 per plane.

This does not construct either coclique or the graph. It strengthens the separate perfect-code characterizations for [the local 343-site seam](https://github.com/eliottcassidy2000/abstract-structures/blob/a003959dc386c8ac423dd3c213981b1f8c4dfadf/concepts/marked-path-jet-comparison/moore-projective-seam-perfect-code-converse.md) and the full 400-coclique shell by extracting an exact compatibility law between *different* full-shell codes.


## No squares either: girth at least five

Suppose C_0,C_1,C_2,C_3 were a four-cycle of distinct closest companions. Write x_i for their indicator vectors. Edge squared distances are 114, and both diagonals have squared distance 210 by the 295 law. The alternating vector z=x_0−x_1+x_2−x_3 is an integral −8 eigenvector, since each pairwise difference is in the −8 eigenspace. The distance identity for a zero-sum linear combination gives ||z||²=4·114−2·210=36, so z is nonzero. Its coordinate sum is zero and for integers |z_i|≤z_i², so its positive mass is at most 18. The [mass lower bound 57](https://github.com/eliottcassidy2000/math/blob/3aeba680e5ab23799d9f0658c5407f059270a520/research/hadamard-moore-endpoint-minimum-integral-mass.md) gives a contradiction. Hence two cocliques with a common closest companion have exactly one such common companion, and the closest-companion graph has girth at least five (if it contains a cycle).
