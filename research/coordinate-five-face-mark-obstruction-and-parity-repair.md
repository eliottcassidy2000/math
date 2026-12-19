# Exact five-vertex mark failure and parity-row repair

The [affine lift through tetrahedral marks](https://github.com/eliottcassidy2000/math/blob/d7816326c12c5e22640c4d945d0bda2c273679fb/research/coordinate-hypergraph-marks-through-quadruples.md) fails on some five-point faces at 3. Here is the complete obstruction and a bounded repair that does not change any existing bit labels.

Let a named family of five-vertex sets be affinely independent in a fixed binary labeling, and form the integer 0/1 marking by putting a 1 above each bit column. A face is bad at any prime **if and only if** it has an anchor such that, after XORing each label on the face with the anchor label, every bit row seen on the other four vertices has weight 0 or 3. All four weight-three patterns must then occur. That anchor is unique. The only bad prime is 3.

For B>0 bad faces, one can repair them simultaneously by adding k shared binary parity rows whenever `B*(5/16)^k < 1`. On each repaired face there is a unit maximal minor, not merely a gcd of minors equal to one. In particular any three bad faces can be repaired by one shared parity row, with no changes on the old rows.

## Classification

Each subset of four already has a unit minor. An odd five-by-five minor containing the all-ones row reduces after complementing bit rows at a base point to an odd four-by-four binary determinant. Its absolute value is at most 3: append a border of +1 to the signed matrix J−2B, giving a five-by-five ±1 matrix with determinant of magnitude 16 times the binary determinant, then use Hadamard's bound. So an obstruction is possible only at 3. At 3 a failed face has rank exactly four. Its unique projective kernel vector has no zero entries, since every four of the columns are independent. Each entry is ±1, and the entries sum to zero modulo three by the all-ones row. With five entries the signs must be four of one and one of the other. The exceptional sign names the anchor.

Complementing rows at the anchor (subtracting the row from the all-ones row) makes its bits zero and preserves the kernel relation. The sum of the other four bits must now be divisible by three, hence has weight 0 or 3. Conversely these weights force precisely the displayed mod-three relation. Affine independence modulo two requires four independent difference columns, so all four nonzero allowable rows occur, realizing J_4−I_4.

## One new row and a global budget

Let y be the four new bits after complementing at the anchor, and let w be their weight. A row repairs this face exactly when w is 1, 2 or 4. Replace row i of J_4−I_4 by y. The resulting determinant is `3*y_i-w`, by the inverse formula `(J_4-I_4)^(-1)=J_4/3-I_4`. For w=1 choose y_i=0; for w=2 or 4 choose y_i=1. The determinant is then ±1. Together with the anchor column and the all-ones row, this is a unit five-by-five minor.

Choose a parity row by drawing a uniform linear functional on the binary label space. The four difference vectors at a bad face are independent, so their four parity readings are uniform on F_2^4. The failing weights 0 and 3 occupy exactly 1+4=5 of the 16 possible words. For k independent rows the expectation of the number of faces not repaired is exactly `B*(5/16)^k`, regardless of correlations between faces. If that expectation is less than one, a repair exists. One may choose the coefficients by conditional expectation: for each face there are at most sixteen words to check in the affine space of still-possible restrictions. Good old faces keep their original certificate.

The all-prime output is a height-one marking map. If an idempotent with height one is required, fixed fresh target axes suffice; this does not claim a one-sided minimum on the original axes, nor a primal/dual compatibility theorem. Compare [guarded allocations in the 3–5–7 wheel](https://github.com/eliottcassidy2000/math/blob/5a8a7d5aaa1b83a774f3dc1a6bb9da88a71d18af/research/chan-pak-357-wheel-exact-stable-run-multiplicities.md): both use an exact local forbidden set, but here averaging needs no common time period at all.
