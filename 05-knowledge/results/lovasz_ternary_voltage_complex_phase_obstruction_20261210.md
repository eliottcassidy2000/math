# A fourth-root gauge repairs one ternary plane pair, but not three directions

[Shannon's ternary Pfaffian proof](https://github.com/eliottcassidy2000/math/commit/cbfd67e528a0c0260473651eea1010450cfe865b) shows that no reorientation by signs can turn the individually marked affine line-tree polynomial into an unsigned one. Allow any nonzero complex scalar per line instead, and ask whether all resulting coefficients of actual tree monomials can have **the same phase** (in particular whether unit scalars can make them all equal). For full translation-invariant affine line families the answer has a sharp division:

* In rank two with exactly two available directions, a complex gauge exists. It requires that the phases be constant within each parallel class and that the two phases have ratio \(i\) or \(-i\).
* With at least three directions in rank two, or with a spanning family in rank \(d\ge3\), **no complex gauge exists**, even allowing different scalars on different lines. Thus this failure is not just an artifact of restriction to real signs.

Fix default orientation by a generator for each direction. In a two-direction affine ternary plane, the six spanning trees are the three lines of the first class plus a line of the second class, or vice versa. The default coefficients have one sign on the first family and the opposite sign on the second. This holds in any pair of directions: translating the plane preserves coefficient signs, and the affine map exchanging the two marked basis generators is an odd permutation of the nine points, while preserving the chosen directed generators at exchange. If the six new phases agree, comparing the three exceptional-line choices within either family forces equal phases for lines within that parallel class. If those phases are \(\alpha,\beta\), the remaining equation is
\[
                         \alpha^3\beta=-\alpha\beta^3,
             \qquad\text{equivalently }(\alpha/\beta)^2=-1 .
\]
Conversely that condition makes the six phases equal. In the plane with at least three available directions, apply this equation separately to each pair. It would require three numbers \(\alpha_1^2,\alpha_2^2,\alpha_3^2\) to be pairwise negatives, which is impossible. The comparison only uses trees supported in each designated pair, so additional available directions cannot repair it.

For higher dimension choose a basis from the available directions. For each two-basis-direction plane, and for **each of its affine translates**, a coordinate-plane tree extends to a global tree using a fixed basis-direction tree in every other coset and fixed lifts of a quotient tree. This is the same [incidence-tree contraction](lovasz_voltage_parallel_contraction_any_rank_20261210.md); the sign ratio of the six extensions is the local ratio by the star-column determinant splitting used in Shannon's proof. Thus the phase within a basis direction is constant in every two-direction plane that contains it. Translating a line along the other basis axes connects all parallel lines, so that direction has a global constant phase. Every pair of basis directions again imposes squared phase ratio \(-1\), contradicting any triple.

Even if one insists only on direction-homogeneous phases, there is a quantitative obstruction to simultaneous pair alignment. For \(d\ge3\) phases and \(u_i=\alpha_i^2\) on the unit circle,
\[
 \sum_{i<j}|u_i+u_j|^2=d(d-2)+\left|\sum_i u_i\right|^2.
\]
Thus at least one two-direction plane has squared phase mismatch at least \(2(d-2)/(d-1)\), uniformly over the gauge. This is a statement about the coefficient phases of the minimum-switch lift count, not about Hamiltonicity outside that model.
