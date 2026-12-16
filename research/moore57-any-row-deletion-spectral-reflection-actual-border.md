# Deleting any block of rows reflects a real bordered graph spectrum

Continuation of the [two-row cubic](https://github.com/eliottcassidy2000/math/blob/84ecec1596886e9581da1d5454320298ef635c70/research/moore57-two-deleted-rows-marked-resolvent-cycle-type.md). Fix any t of the 56 rows of a hypothetical degree-57 edge-rooted grid. Write H_S for the induced grid adjacency on those rows. Adjoin the 56 **actual column-neighbor vertices**, each joined to its cell in each chosen row, and let M_S be the adjacency of this bordered induced subgraph. Work in column contrasts, i.e. functions on each of its t+1 rows summing to zero, and write superscript 0 for restriction to that invariant subspace.

The adjacency H_{S^c} on the undeleted grid has contrast polynomial
```
det(zI-H_(S^c)^0)
 = (z-7)^(1617-55t) (z+8)^(1408-55t)
   * det((z+1)I+M_S^0).
```
Negative exponents mean exact cancellation, not a virtual graph interpretation of M_S. In particular **every 26-row choice** in a completion forces at least 22 linearly independent contrast eigenvectors of its actual bordered graph at eigenvalue 7. Every 30-row choice forces at least 242 at 7 and at least 33 at -8. For t<=25 there are no negative exponents, and the nonprincipal variable spectra are exactly the reflection mu ↦ -1-mu of the same physically marked bordered graph, in addition to the fixed factors.

Proof: abbreviate w=z+1 and D=(z-7)(z+8). On the erased row-contrast block the resolvent is (wI+H_S^0-ZZ^T/w)/D, with Z the t stacked copies of I_55 from the column-neighbor row. Apply Jacobi's complementary-minor identity on the full row-contrast space, whose characteristic polynomial is w^55(z-7)^1617(z+8)^1408. The factor w^55 combines with the Schur complement to give det of the actual matrix [[wI+H_S^0,Z],[Z^T,wI]], exactly det(wI+M_S^0). Dividing by D^(55t) proves the formula. Row-constant spaces are invariant by the matching law; thus these determinant calculations do not mix them into the contrast read.

The border cannot be replaced by an arbitrary clique. It is an independent marked row of actual neighbors, and has the same column coordinate in all selected rows. This makes it possible to check a partially specified family of 26 or more rows without first giving the rest of the graph. It does not force any required eigenspace to be impossible, so the existence question remains open.
