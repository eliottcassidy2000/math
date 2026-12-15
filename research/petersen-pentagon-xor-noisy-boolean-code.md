# The 64 Petersen switches give only one full Boolean code

Use the six-pentagon chart in [the Platonic incidence note](https://github.com/eliottcassidy2000/math/blob/347ac1e9ffbcff780c408925eda04d87334f29f6/research/petersen-pentagon-xor-platonic-dual.md) and the [64-case Smith calculation](https://github.com/eliottcassidy2000/math/blob/c52332a61cc3e28500e633a2ab5d11b58a4c409a/research/petersen-pentagon-transversal-smith-all-64-cases.md). Let B be the coherent 6-by-10 binary incidence matrix, and m the mask of switched rows. For x a six-bit input the ten outputs are
`B_m^T x = B^T (x + (m dot x) 1)`,
because each column has odd weight 3, hence B^T 1=1. Also BB^T=I over F2.

If m has even weight, the input shear is its own inverse: all 32 even charts have exactly the SAME [10,6,3] code. If m has odd weight, its kernel is the common offset 1 and its image is m-perp. Thus the remaining 32 charts have exactly the 32 distinct codimension-one subcodes of C specified by odd masks. The input kernel is the same for all odd switches, but the protected output subcode need not be.

The exact small-error census is given here by an executable direct certificate. In the six-by-ten chart the column masks are `[52,26,35,13,41,14,19,21,38,56]`. For each m=0,...,63 and x=0,...,63 compute the ten-bit output as the parity of `x & (column XOR m)` at each column, and deduplicate outputs. The minimal positive weight is 3 in every chart. Counts of weight-three words are:
- even m: 10;
- odd weight 1 or 5: 5;
- weight 3 with m a face: 7 (exactly one output coordinate is identically zero);
- weight 3 with m not a face: 3 (no dead coordinate).

A weight-three word marks the exact triple of erasures that is fatal to unique decoding of the visible input; every two erasures or one wrong output are repairable. This is independent of the integral Smith index. A coordinate is dead iff its column is m, directly from the formula.

To recover the actual x even for an odd switch, any one additional odd-weight input probe resolves the common offset in the clean model. With up to f corruptions and q erasures, the two antipodal inputs x and x+1 agree in the ten old reports; hence 2f+q+1 extra reports that distinguish them are necessary. For one corruption or up to two erasures, three copies of any one odd probe suffice and attain the bound, because the old code has distance 3. This last sufficiency is not asserted for larger mixed error budgets.
