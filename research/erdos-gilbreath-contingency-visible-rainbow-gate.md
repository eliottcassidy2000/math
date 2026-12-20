# Fixed tables detect only the row rainbows visible in a column

Fix any nonempty contingency table between row shores of names and column shores of slots. Keep exactly its permutations, allowing all single transpositions that preserve the table. Give swaps within each row arbitrary named colors; give swaps across different rows a color depending only on the unordered **pair of rows**, not the names or slots. Colors may be shared between the two rules.

The spanning-tree color law factors into independent categorical draws **iff** both conditions hold:
1. No named triangle within a row has three colors.
2. No triangle of three different rows has three cross-pair colors **and** positive entries for all three rows in a common column.

Thus an invisible row triangle may be rainbow with no consequence. For rows and columns of size (2,2,2), the table ((1,1,0),(1,0,1),(0,1,1)) permits three different row-pair colors: no column sees all three rows. In contrast, with the same three row shores of size two, the two-column table ((1,1),(1,1),(1,1)) detects a rainbow on those row pairs in either column. This extends the [single cross-color result](https://github.com/eliottcassidy2000/math/blob/c8d2d8b5d149c8d593c979ee43e827a98deb22dd/research/erdos-gilbreath-contingency-shore-colored-factorization-gate.md).

## Proof

Write I_c for the within-row contribution to color c and X_c for the cross-row contribution. The graph is connected: match the row pattern slot-by-slot using within-column swaps, then match the names using within-row swaps.

Every within-row transposition acts everywhere on the chart and conjugates each X_c to itself, since both the row-pair color and the criterion for a cross-row swap (its two names must occupy the same slot column) are unchanged by relabeling within a row. Hence [I_c,X_d]=0 for all c,d.

The I_c act through the product of the row symmetric groups, whose action is free. Their commutators have coefficients on 3-cycles of names in one row. In a given row the [full rainbow calculation](https://github.com/eliottcassidy2000/math/blob/e5f3726567df3f34ad46ea4ff30ca6bf450e3d05/research/weil-permutation-fence-rainbow-triangle-exact-factorization-gate.md) gives one oriented difference precisely for the rainbow triples involving the two test colors, with no cancellation between triples.

For the X_c, freeze the set of names in each column. Cross-row swaps preserve these sets. On each resulting Cartesian column board the operators are sums of transposition Laplacians on its full slot permutation graph, with same-row swaps omitted. In the commutator, triples with two names from the same row contribute nothing: the two cross swaps have the same color. Triples with three distinct rows contribute exactly when the three cross-pair colors differ. Their availability is exactly the common-column test. Triples in different columns do not interact, and the cross commutators are supported on 3-cycles of names in three different rows. They cannot cancel the within-row commutators, whose entries use only names in one row.

Finally the induced total Laplacian commutes with every color. Its within-row sum is central in the product of row groups and commutes with the cross operators by the conjugation argument. On each fixed-set column board, the cross-row sum is the central all-transposition sum minus the within-row transposition sums **in that column**; these latter sums commute with every X_c by invariance under the subgroup relabeling names of the same row within that column. The total cross sum commutes with the I_c as before. Whitening by the total on the constant-free space therefore preserves the pairwise commutation test, and the [determinant-pencil equivalence](https://github.com/eliottcassidy2000/math/blob/e5f3726567df3f34ad46ea4ff30ca6bf450e3d05/research/weil-permutation-fence-rainbow-triangle-exact-factorization-gate.md) converts this exactly into the categorical factorization. This is a statement about permutation repair trees, not actual prime runs.
