# The nine-point q=4 unital lifts all its secants in one Hesse chart

[Shannon's distinct-line proof](https://github.com/eliottcassidy2000/math/blob/e1d55376702d513a1266b567e71ad3ce0c776092/research/project11-witt-projective-plane-arc-load-classification.md) uses the nine points of the q=4 Hermitian unital. In contrast to the [four separate degree-60 face lifts](https://github.com/eliottcassidy2000/absolute-shtuka/blob/80cebbd490f732cb9bcacb404a2a49802a96d4be/notes/project11-degree60-four-faces-no-common-witt-line.md), here all the marked secants lift **in one chart**, to every 2-adic precision. It is enough to use the nine toric points below, not a lift of the entire finite projective plane.

In W(F4), let ζ be a primitive cube root of unity. For i,j,k in Z/3, take
```
A_i=(1,−ζ^i,0),   B_j=(0,1,−ζ^j),   C_k=(−ζ^k,0,1).
```
They reduce to the nine F4 points of x³+y³+z³=0: exactly two coordinates are nonzero and each nonzero cube is 1. All three same-family triples lie on the three coordinate lines. A triple with exactly two points in one family and a third outside is independent even in residue, since the first two span its coordinate line over F4 and the third is off that line. A triple with one point of each type has determinant 1−ζ^(i+j+k). It vanishes identically if i+j+k=0 in Z/3 and is a unit otherwise. Thus all twelve marked secants (three coordinate lines, nine mixed) and all 72 nonincidences of triples are preserved simultaneously, without a change of coordinates between faces.

This lifts the marked unital incidence, not the entire PG(2,4) incidence or its finite counting interpretation over W(F4). In particular the finite omitted-line count is a separate result. The useful next test is whether a chosen extra exterior point and its incident secants lift with these same nine points held fixed.
