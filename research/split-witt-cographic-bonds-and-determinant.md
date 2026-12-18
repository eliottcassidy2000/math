# Root-free rank and determinant of the critical split-Witt forest factor

[Two-anchor split reconstruction and the leafless-component criterion](https://github.com/eliottcassidy2000/math/blob/fc322ae7ff83177930d44762381c3195c2536768/research/split-witt-two-anchor-quartet-cographic-reconstruction.md) give a cographic representation. This yields an exact rank formula, an integral cycle obstruction, and a Laplacian determinant for the leading term, not only a total forest count.

Contract all ineligible edges in the reconstructed unrooted collision tree, then identify every vertex carrying a named leaf into one vertex. Call the resulting connected multigraph H. It can have loops. Write E for its surviving edges before or after the leaf identification (the edges are still individually named). For a subset F of edges:
```
rank(F) = |F| - (#components(H-F)-1).
```
Indeed, a relation among the marked cut indicators supported on F is an assignment of potentials to components of H−F, modulo an additive constant. This identifies the full integral relation module with Z^(#components−1), not merely its rational rank. Minimal nonzero support is a bond of H (an inclusion-minimal nonempty edge cut). Its relation has all coefficients ±1 in any orientation. To see minimality, every nonconstant potential gives a cut by taking a nonempty proper level set with no ties across the cut. Conversely a bond leaves exactly two components, so its relation is unique up to scalar. Thus reducing mod any prime gives the same support criterion. In characteristic two it is a literal XOR on the clade marks.

Allow one positive length w_e per edge. The complete depth polynomial is
```
P_H(w) = sum_(J spanning connected in H) prod_(e notin J) w_e.
```
The degree is |E|−|V(H)|+1. Under a common scale t on all lengths, its leading coefficient is
```
(prod_e w_e) det L_red(H; conductances 1/w_e).
```
This follows because the minimum-size connected spanning subgraphs J are precisely the spanning trees. Equivalently, expand a reduced signed incidence Laplacian by Cauchy–Binet: a reduced incidence minor is ±1 for a spanning tree and zero otherwise. Loops are included in the prefactor, not in the Laplacian. These formulas are independent of the ordering of the leaves and preserve the marked edge labels.

Small checks: for k triple children partitioning the bank, H has a center, the identified leaf vertex, and k parallel edges. Its top coefficient is sum_i prod_(j≠i) w_j; the bond through the center is the unique minimal relation. With two unmarked internal vertices A,B, take two parallel spokes from each of A,B to the identified leaf vertex and one bridge between A,B. This can be realized by four triple children and a 6|6 overlap. At unit length there are eight spanning trees: four with no A–B edge, four with it. The polynomial is 1+5t+10t²+8t³, matching [Euclid's diamond](https://github.com/eliottcassidy2000/abstract-structures/blob/356b137fd42b5376546290e2d4543be52cbff1fb/abstract-concepts/frobenius-witt-outerplanar-forest-realizability.md) while exhibiting each missing cubic as a named bond. Both missing cubics have the A–B edge, and each uses both spokes from one of the two vertices.

The result concerns exact local split obstructions and the forest factor. It does not identify the remaining constants of the Haar integral, and it supplies no cross-prime comparison or absolute shtuka.
