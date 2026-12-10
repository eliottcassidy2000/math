# The deepest conductor defects have to pair, not merely balance in total

[Euler's three-simple-chart obstruction](https://github.com/eliottcassidy2000/math/commit/a60a861dddd42c45bab07196a717133e63892896) comes from three independent demands at the top Smith order. There is an exact local rule for any jet lengths and any configuration in one residue class: **a split conductor extension must have exactly two marked nodes contributing at the deepest order, and their highest surviving pole orders must match**. The two leading principal parts then cancel coefficient by coefficient. Three or more active nodes already certify nonsplitting, without reading the rest of the Smith spectrum.

Let all marked nodes lie over one residue u; separate different residue classes first using the integral Chinese remainder theorem. Keep the notation A,B,C of the [conductor pairing](harmonic_hermite_jet_conductor_residue_self_duality_20261210.md). Let lambda>0 be the largest jet order and put
```
pi^lambda/P(X) = sum_i sum_l d_(i,l)/(X-a_i)^l.
```
By the [principal-part bound](https://github.com/eliottcassidy2000/math/commit/fd9dc2f479a7bd1eea4e1f16d282dab568036d74), every d_(i,l) is integral and at least one is a unit. Write L_i for the largest l with d_(i,l) a unit, or zero if no such l exists. Put L=max L_i. The exact multiplicity of lambda is L in each side B/A and A/C, and sum_i L_i in the middle B/C.

## Why the two extremal readings differ

In the global inverse Hermite matrix scaled by pi^lambda, reduce each value/jet column mod pi. Its rational representation after dividing by the common monic polynomial P-bar is a Laurent polynomial in 1/(X-u). At node i the surviving highest pole is L_i. The column for jet number j lowers it by j (and vanishes for j>=L_i). The columns from a node with L_i=L are therefore a triangular basis of the complete span of poles 1 through L. All other columns lie in this same span. Thus the rank of the scaled inverse reduction is L, which exactly counts the largest Smith factors. The complementary module has the same count by residue duality.

For the middle B/C the inverse of the local conductor multiplication is multiplication by 1/P_i in the truncated local algebra. After scaling by pi^lambda its reduction is multiplication by U^(r_i-L_i) times a unit, or zero if L_i=0. The rank is L_i, with different nodes in separate direct summands. They therefore add instead of sharing a pole span.

## Forced cancellation

The left side pi^lambda/P reduces to zero as a rational function over the residue field. Group the right side by pole order at u. For every l, the sum over i of the reduced coefficients d_(i,l) is zero. In particular the largest pole cannot occur at only one node, so at least two of the L_i equal L. If a module splitting held, its top count would be 2L, forcing sum_i L_i=2L. This is exactly two active nodes, both of order L, with their entire surviving principal parts negatives of each other. If any further node is active, the excess sum_i L_i-2L is the exact top-count mismatch.

For several residue classes, apply this argument to each **own** top order after the Chinese remainder decomposition; an imbalance in one cannot be repaired by another. Conversely two balanced nodes remove just the deepest-count obstruction, not all lower-count or pairing obstructions. In particular the split dyadic cubic-root example can still fail the [orthogonal diagonal test](https://github.com/eliottcassidy2000/math/commit/c721a705ff6477edc097b23378add5d8ffd176e9). This is an exact hierarchy of necessary readings, not a theorem that all local charts split.
