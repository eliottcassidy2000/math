# All 4,095 available width-24 labels lift the full fourth moment

[Hadamard's four hyperplanes](https://github.com/eliottcassidy2000/math/blob/45093b60dc628f8311dc5fcf4be8251cc593e85c/research/roth_dyadic_fourth_mod64_exact_4095_of_4096_at_24_20261215.md) classify the width-24 moment packets when the first three moments are exact and the fourth is prescribed only modulo 64. The same classification is exact when **all four moments are prescribed to arbitrary 2-adic precision**. No additional failure appears beyond the one missing refined label. The missing label remains the sharp obstruction from [the unrestricted four-moment calculation](https://github.com/eliottcassidy2000/math/commit/5fc957aaa656ddfd179b01f94503a1e162c03c26).

Write Z,W,U,V for the first four power sums, R=2U−W, Q=V−2W. The refined label reads Z mod 8, W mod 16, R mod 32, Q mod 64. For each coarse label other than the exceptional one, a seed with all four classes mod 4 exists at width 24 and [Shannon's four-variable chart](https://github.com/eliottcassidy2000/math/commit/1769413789feaac3c26a85180b1ba4873d053449) lifts fully. It remains to refine one of the four exceptional seed families without changing the already prescribed low bits.

## Split the monochromatic rail one digit deeper

In an exceptional family, one parity group has four entries, all in one residue r mod 4. Both classes of the opposite parity are occupied. Choose the size-4 shifts to match the refined label as in Hadamard's proof. The effect on the refined label of how many of the four monochromatic entries take a +4 shift depends only on its parity: the columns for these entries are identical modulo two. If the required parity is even, choose exactly two of the four entries to take the shift. If odd, choose exactly one. Thus the four entries include both r and r+4 modulo 8, with no effect on the matched refined label. Mark one entry of each of these two mod-8 classes and one of each occupied opposite-parity mod-4 class. Freeze the other twenty entries.

Now change each marked entry x by 8h. The four normalized increments are
```
ΔZ/8  = h
ΔW/16 = xh + 4h²
ΔR/32 = ((3x²−x)/2)h + (12x−2)h² + 32h³
ΔQ/64 = ((x³−x)/2)h + (6x²−2)h² + 32xh³ + 64h⁴.
```
All are integral, and all nonlinear coefficients are even. On the four marked columns this map is affine-linear modulo 2, with the same matrix as its Jacobian mod 2. Its normalized determinant is 3 Vandermonde(x₁,x₂,x₃,x₄)/8: start from 24 times the Vandermonde for the power sums, use the factor 2 of the R row, the four factors 8 from the shifts, and divide by 8·16·32·64. The Vandermonde has valuation exactly 3: the same-parity pair r,r+4 contributes 2, the opposite rail's two classes contribute 1, and the four cross-parity pairs contribute zero. Thus the normalized Jacobian is a unit at every integral h. A unique linear seed and then a unique Hensel bit at every order solve *all four* target rows, not only the first three. The four increments leave the refined label unchanged as required.

Combining with Hadamard's four-hyperplane census proves that exactly **4,095 out of 4,096** refined labels at width 24 admit full realizations, uniformly over every higher continuation of each label. In the exceptional families the missing mod-64 label has no seed, while any covered label admits a mod-8 split with four movable entries. This strengthens the mod-64 classification, not the global Roth construction or an assertion of more source-allowed shallow slips.

The mechanism is a one-digit delayed chart, not a change in marginal counts: keeping the actual two representatives r and r+4 produces the fourth Jacobian direction. This is analogous to [the divided-jet composition carry](https://github.com/eliottcassidy2000/abstract-structures/blob/f520c5304bd99d2ab957be5fe088a5d0d329bf2/abstract-concepts/divided-jet-composition-carry-and-outer-read.md) only in its distinction between observing and independently lifting named reads. See [marked Newton repair](https://github.com/eliottcassidy2000/each-problem/blob/main/gilbreath/minimum-newton-repair-geodesics.md) and [parity affine gluing](https://github.com/eliottcassidy2000/translations/commit/dd92257df3f261a7644e894edd4fbd543b158b6d) for different chart constraints.
