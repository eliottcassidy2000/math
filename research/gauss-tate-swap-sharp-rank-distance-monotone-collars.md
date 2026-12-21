# Sharp swap rank error when blocks can move up a common flag

[Riemann's common-decomposition bound](https://github.com/eliottcassidy2000/abstract-structures/blob/c628a1c81e41b01d46deb655adf46141637a18a6/abstract-concepts/tate-exchange-and-tournament-splice-bit-cost.md#sharp-ordinary-rank-distance-for-one-common-decomposition) handles a common block partition on one register. The projection argument extends to a changing sequence of operators that may mix blocks, provided the amount of upward motion is budgeted in the **same coarse flag**. This tests a larger restricted model than a fixed decomposition, without claiming the full Tate exchange lemma.

## Exact one-sided transport theorem

Let V=V₁⊕⋯⊕V_b with d_i=dim V_i, and let S be swap on V⊗V over any field. Fix a nondecreasing f:{1,...,b}→{1,...,b} with f(i)≥i. Allow all linear operators X satisfying

    X(V_i⊗V) ⊆ (V_1⊕⋯⊕V_(f(i)))⊗V.

Then the exact minimum rank error is

    min_X rank(S−X) = Σ_{i<j, j>f(i)} d_i d_j.

**Lower bound.** Restrict the input to the direct sum of V_i⊗V_j for j>f(i), and project onto its swapped summands; then identify outputs by swapping them back. The S term becomes the identity. An X term from input pair (i,j) to output pair (α,β) must have α≤f(i). To survive projection it must also satisfy α>f(β). Monotonicity then forces β<i. Hence after the identification the X term strictly lowers the first block index, and the compressed difference is invertible.

**Sharpness.** For each i<j with j≤f(i), implement true swap on V_i⊗V_j and its paired summand V_j⊗V_i; both directions are allowed since f(j)≥j. Swap also within diagonal summands. On every other paired summand use the identity, which is allowed. Swap minus identity on such a pair has rank d_i d_j by its kernel of pairs identified by swap. This works in characteristic two as well.

Taking f=i proves the old rank distance even for all flag-preserving operators, not merely block-diagonal ones. Equal blocks and f(i)=min(b,i+w) give relative rank error exactly (b−w)(b−w−1)/(2b²).

## Consequence for changing block operators

If operation k can move the first index upward by at most w_k, in the same coarse flag, then its product fits the envelope w=min(b−1,Σ w_k). More generally compose the monotone envelopes. Rearrangements and arbitrary linear operations on the second register cost no movement in this estimate. Thus a bounded number of layers each having o(b) upward movement still cannot come closer than 1/2−o(1) in relative rank to swap; achieving relative error ≤ε<1/2 requires total upward movement at least (1−√(2ε))b−O(1). The formula is an exact optimum for the final envelope, not an assertion that every extremizing operator factors into a specified sequence of physical gate menus.

This extends the [classical permutation and rectangle comparison](https://github.com/eliottcassidy2000/math/commit/b66796d70b3b6eda6341f4fd6635c143d775ef8c), but the error here is ordinary *matrix rank*, not wrong-input fraction. The exact minimum is supported by a submatrix guaranteed invertible for **all** choices of legal coefficients. Compare the [private chain capacity](https://github.com/eliottcassidy2000/math/commit/0ca01398bc252fe730176fdfd4fa7ff1d462a0c2): there a message merger cannot be reversed; here a triangular movement budget protects a transverse swap block. The full [Tate exchange lemma](https://github.com/openai/math/blob/main/preprints/The-Tate-conjecture-for-divisors-in-positive-characteristic-December-19-2026/paper.pdf) does not assume a common coarse flag, so this is not a replacement for its geometric tensor argument.
