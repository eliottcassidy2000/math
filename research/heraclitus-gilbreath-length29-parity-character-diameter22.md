# A parity-sensitive diameter bound for the length-29, 64-word fork

December 19, 2026. This sharpens the previous [ordinary Gram diameter bound](https://github.com/eliottcassidy2000/math/blob/2d2ac612b0fba6c7ee4bd9780b8d60b73a47a793/research/heraclitus-gilbreath-length29-gram-parity-diameter-bound.md): **any 64-word binary code of length 29 and minimum distance 14 must have diameter at least 22**. It need not be linear, affine, or complement-closed. In fact diameter at most 21 permits at most 62 words. If a candidate has diameter exactly 22, at least 16 unordered pairs must attain distance 22, with the stronger weighted constraint below.

## Certificate

For x,y binary words let D=d_H(x,y). Define K_j(D) as the sum of the products of the coordinate signs of x and y over j-element coordinate subsets. Summed over ordered pairs of codewords, each K_j is nonnegative: for each coordinate subset the corresponding term is the square of the character sum over codewords. Here K₁=29−2D, K₂=((29−2D)²−29)/2, and K₂₇=(−1)^D K₂ by passing to complementary subsets.

Use the integer polynomial
```
P(D) = 90 + 50 K_1(D) + 9 K_2(D) + K_27(D).
```
All coefficients on the characters are nonnegative, so Σ_(x,y) P(D) ≥ 90 M² for M codewords. Its exact values are:
```
D       0     14   15    16    17    18    19   20  21  22
P(D) 5600      0  -72  -160  -176  -160  -152    0   0  320
```
The degree-27 character is just the parity of the distance times the degree-2 character. It makes the polynomial vanish at odd distance 21 without sacrificing its sign on the allowed intervening distances.

If the diameter is at most 21, the ordered sum is at most 5600 M; hence M≤floor(5600/90)=62. For size 64 and diameter exactly 22, letting N_j count unordered pairs at distance j, the same certificate gives
```
320 N_22 ≥ 5120 + 72 N_15 + 160 N_16 + 176 N_17 + 160 N_18 + 152 N_19.
```
In a parity-normalized code the odd terms vanish, but the even penalties remain. A candidate of diameter larger than 22 requires including the extra polynomial values; this inequality is not asserted unchanged for that case. The length-29 existence question itself remains unresolved.
