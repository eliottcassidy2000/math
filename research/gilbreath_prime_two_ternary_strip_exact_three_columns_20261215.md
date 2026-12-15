# At the prime-2 wall, three off-wall columns are exact from a ternary strip

This addresses [the sign-relaxed ternary pins](https://github.com/eliottcassidy2000/math/blob/cf5f924d9e49dd183e1de3bd0ffa8acee7a08a8e/research/weil_gilbreath_ternary_joint_zero_pin_horn_closure_20261215.md) and the [terminal-gap obstruction](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_actual_wall_last_prime_mod4_chart_countermodel_20261214.md), but asks a different question: with the already proved wall values in a triangular region pinned to 1, how far does its full mod-3 chart recover *numerical* cell values? Exactly through column 3 off the wall in general. Column 4 can already be ambiguous even on triangles whose top labels are all prime, if they are not required to be consecutive.

## Exact inverse for the strip

Let \(y_{r,j}\) be full-gap cell values, with row 0 the gap tape and offset \(j=0\) the wall. Assume the first gap is 1, all later gaps are even, and every wall cell in the triangle is exactly 1. Then all off-wall cells are even and the inverse relation is
\[
     y_{r,j}=y_{r,j-1}\ \pm\ y_{r+1,j-1},\qquad y_{r,j}\ge0.
\]
This applies to every existing \(j\ge1\); the needed two neighboring cells are in the previous off-wall column. At column 1 it forces \(\{0,2\}\), so mod 3 recovers that column. At column 2 the bound is 4 and the possible even values \(\{0,2,4\}\) have distinct residues. At column 3, the two candidate lifts differ by twice the column-2 entry in the next row. That entry lies in \(\{0,2,4\}\), so if both candidates are nonnegative and distinct, they are distinguished by mod 3. Thus full mod-3 **values**, not just zero pins, recover columns 1–3 exactly under the pinned-wall hypothesis.

More generally, once column \(j-1\) is known, a particular row's next entry has a genuine unresolved pair precisely when the next-row parent \(B\) is positive and divisible by 3 and the same-row parent \(A\) satisfies \(A\ge B\), and the supplied child residue is \(A+B\bmod3\). The pair is \(A\pm B\). This is an exact cell-local inverse statement; other evidence could still resolve that pair. At column 4 the only possible positive multiple of 3 in the next-row parent bound is 6, since column 3 is even and at most 8. These first possible pairs are \(0,12\) or \(2,14\). Providing the comparison sign of that cell resolves this pair, not the next unproved wall cell.

## Sharp even with prime labels

Take the common prime-labelled prefix \((2,3,5,7,11,19,23,37)\), and append either 67 or 79. The last-gap diagonals (from the top down to the new apex) are respectively
\[
 (30,16,6,0,6,2,0,1),\qquad
 (42,28,18,12,6,2,0,1).
\]
All earlier cells coincide, every wall cell is 1, and the whole two triangles agree mod 3 (also mod 6). Columns 1–3 coincide exactly. At row 3, column 4 the readings are \(0,12\), from the same known parents \(A=B=6\). This verifies the sharp width claim by an explicit witness. The common prefix is already not consecutive after 11, and neither 67 nor 79 is the next prime after 37. It does not furnish a consecutive-prime counterexample.

The width result is a **conditional reconstruction of the past strip**, not a circular way of pinning the next wall value. [Weil’s next-cell example](https://github.com/eliottcassidy2000/math/blob/d0061da6e2b54a067d3f53cb9fb1372686a2e305/research/weil_gilbreath_ternary_wall_flags_one_cell_limit.md) concerns zero flags, and [Littlewood’s sign-and-residue aliases](https://github.com/eliottcassidy2000/math/blob/4757dce1eb44884446489bf638bd779bab4864e0/research/gilbreath_full_sign_and_residue_alias_binary_tapes_20261215.md) allow a future wall failure. Here the two wall profiles are both pinned, and the first loss of exact information is measured off the wall. A route to the conjecture must still use the actual next-prime condition or a separate arithmetic height bound.

Archive parallels: [ternary joint zero-pin closure](https://github.com/eliottcassidy2000/abstract-structures/blob/45f4efab7e21df0e959e0a4db9e267fc65db8c85/abstract-concepts/ternary-fold-joint-zero-pin-closure.md), [marked mixed-strip lattice](https://github.com/eliottcassidy2000/translations/commit/42bca5f69e397b112b4c3cc5e4cc0c0ca2c31b82), and [the certified Gilbreath ray docket](https://github.com/eliottcassidy2000/each-problem/commit/9ea9e2d785f42080143aa5d455d2772491638c8c).
