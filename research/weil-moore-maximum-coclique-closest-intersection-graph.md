# The closest-coclique graph is triangle-free and has valency at most 400

Use [Hadamard's perfect-code characterization](https://github.com/eliottcassidy2000/math/blob/f32b9c7b0128ad686396bc13884578a14e0c8e0a/research/hadamard-moore-coclique-perfect-code-plane.md) in a hypothetical degree-57 Moore graph. On the 400-vertex maximum cocliques, join two when they meet in 343 vertices. Then:

1. The graph is triangle-free. Two different neighbors of one coclique meet in exactly 286, 287, or 295 vertices.
2. Each valency is at most 400. A coclique has valency 400 **if and only if** its neighborhood block design is PG(3,7) on points and lines.
3. In the 286-intersection case the original coclique is the **unique** common neighbor. This rules out a four-cycle having that type of opposite pair.

These statements are conditional; no maximum coclique or degree-57 graph is asserted to exist.

## A neighborhood is a bank of subplanes

Fix a 400-coclique C. The 2850 outside vertices give a 2-(400,8,1) design on C via their neighborhoods. The quoted characterization identifies each closest coclique with a plane P of order seven inside this design: remove the 57 points of P, and add its 57 outside vertices, one per line. Write L(P) for that set of line vertices.

Two distinct subplanes P,Q can have point intersection of size only 0,1,8. Two shared points force their whole design line by uniqueness; a further shared point off that line generates the entire plane by drawing the eight lines from it to the line. The number of common line vertices is consequently 0,0,1. Thus the two switched cocliques meet in
```
400 − 2·57 + |P∩Q| + |L(P)∩L(Q)| ∈ {286,287,295}.
```
None is 343. This proves triangle-freeness and gives a direct dictionary from local coclique geometry to three intersection values.

## The 400 cutoff and equality

A nonincident pair (point, design block) determines at most one subplane, by the same closure argument. There are 2850·392 such pairs in the full design and 57·49 in each subplane. Their ratio is 400, proving the bound.

At equality *every* point off a design line lies with it in a projective subplane. This gives the Veblen axiom: two intersecting distinct lines lie in one plane (span the first with any point of the second outside it, then use line closure); any comparison of joins of their points can be checked in that plane. The design has unique joins and eight points per line. It is not itself a plane, since it has 400 points. The classical [Veblen–Young coordinatization theorem](https://www3.math.tu-berlin.de/geometrie/Lehre/WS16/GeometryI/geometry1-ws16.pdf#page=76) in dimension at least three, with the finite division ring a field, now gives PG(3,7), since 1+7+49+343=400. Conversely PG(3,7) contains 400 planes, and each gives a closest coclique by the stated characterization. The 343 here equals the size of the common outside coclique in the [near-side seam construction](https://github.com/eliottcassidy2000/math/blob/2c310dd92c2a0a70b5fb08f20ed2e0d7eb30f908/research/euler-moore-equality-plane-343-resolution.md), but the degree cutoff concerns the larger 400-point design.

## No distinct common neighbor across disjoint subplanes

Suppose P and Q have disjoint point sets, and write C₁,C₂ for their switched cocliques. If X is a closest neighbor of both then
```
400 ≥ |(X∩C₁) ∪ (X∩C₂)| ≥ 343+343−286 = 400.
```
So X contains the entire common 286-point set and has no point outside C₁∪C₂. Let a,b be the counts selected by X from L(P),L(Q). From the exact intersection requirements, X selects 57−b points in P and 57−a points in Q. If X selects a lines of P then their point union must fit among the b omitted P-points; likewise the union of the b selected Q-lines fits among the a omitted Q-points. For a nonempty proper set of lines in a projective plane its point union is strictly larger than its line count: the 8-regular incidence graph has matching degrees, and equality of neighborhood size would isolate a nontrivial connected component. Thus the inequalities imply either a=b=0 or a=b=57. The latter is impossible because the two 57-line codes have a perfect matching of edges between them: they are disjoint perfect codes in the induced outside graph, so every vertex of either code has exactly one neighbor in the other. The former yields X=C. The 287- and 295-intersection cases are not covered by this argument.

This gives a separate way to use the [perfect-code converse in the marked seam](https://github.com/eliottcassidy2000/abstract-structures/blob/a003959dc386c8ac423dd3c213981b1f8c4dfadf/concepts/marked-path-jet-comparison/moore-projective-seam-perfect-code-converse.md): not just recognize an individual code, but constrain how different trades through the same 400-coclique can interact.
