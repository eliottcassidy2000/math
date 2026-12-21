# Million-depth parity certificate survives arbitrary two raw errors and a full affine mask

Extend [Euler's location-dependent incidence bound](https://github.com/eliottcassidy2000/math/blob/fbf27468767796b67ff19d108a56c386a7012f5a/research/euler-gilbreath-million-raw-parity-error-bound.md), [Hadamard's gap/ending mismatch dictionary](https://github.com/eliottcassidy2000/math/blob/e4480f06794d0915cfaa62b199eed652b25447b3/research/hadamard-gilbreath-dyadic-driver-exact-prime-ending-distance.md), and the [two-cap million-prefix certificate](https://github.com/eliottcassidy2000/math/blob/bd026b61d6a485373be562ff4578b88e357f26df/research/gilbreath-million-gap-coarse-parity-renewal-368-and-219-driver-certificates.md).

Fix the same 1,048,576 half-gaps from prime3 through 16,290,089, and endpoints j=512,...,1,048,575. Assume the true half-gap cap77 and binary row146 are supplied. The 366 driver bits with r=146,...,511 need at least 76 ones. These tests are about robustness of that parity readout with cap/reset separately established. They do not prove the reset for a corrupted or infinite tape.

## 1. All one and two raw errors, not only sparse high offsets

For endpoint j let e_r be the Pascal reading of the last 512 top parity bits. A flipped raw offset k (counting backwards, starting at the gap immediately preceding the appended gap) changes exactly the incidence mask 1[k submask r]. Write
  A_k = # {r in [146,511] : k submask r},
  W_k(j) = sum over these r of e_r(j).
Let W=W_0, the unperturbed one count. Then the exact corrected count is
  W_after_one(k) = W + A_k − 2 W_k.
For two distinct offsets k,l, mask intersection is exactly the mask of k OR l, so
  W_after_two(k,l) = W + A_k + A_l − 2 A_(k OR l)
                   − 2 W_k − 2 W_l + 4 W_(k OR l).
This is an integer tensor read, not a probabilistic independence argument.

Exact scan over all 1,048,064 endpoints and all 512 offsets gives minimum W_after_one=131, at j=916035, k=389. The actual unperturbed count there is143. Thus every arbitrary single raw error leaves at least 55 spare ones beyond the necessary76.

For pairs, if either A_k<=31, the uniform one-error minimum gives W_after_two>=131−31=100. Otherwise both belong to the 217 offsets with A>31; scan all 23,436 unordered pairs of those offsets. The exact minimum in that restricted bank is122, at endpoint293655, offsets9 and128 (unperturbed count200). Consequently **every pair of arbitrary raw parity flips leaves at least100 ones**, not just76. We have not computed the exact unrestricted two-error minimum. It lies between100 and122. This also proves robustness to a *third* raw error of incidence size at most24, regardless of the positions of the first two.

A single wrong mod4 prime-ending label in the window affects at most two adjacent half-gap parity bits, since the half-gap parity is the XOR of the endpoint residue bits. Thus an arbitrary single wrong prime-ending report is covered. This uses Hadamard's distinction between raw-gap and integrated ending mismatches in the actual direction needed for a robust wall certificate.

## 2. An entire ten-dimensional structured error space is safe

Consider an arbitrary subset of raw offsets {0,1,2,4,8,16,32,64,128,256}. Each mask is a degree<=1 monomial in the nine bits of driver address r. Simultaneously flipping any subset is therefore exactly addition of an arbitrary affine Boolean function on that nine-dimensional address. The smallest one count from this entire 1024-element space is obtained by
  (366−max_s |sum_(r=146)^511 (-1)^(e_r(j)+s dot r)|)/2.
This is the ordinary finite Walsh transform of the masked driver-sign vector in the same endpoint chart. The exact maximum absolute Walsh coefficient over all endpoints and all 512 frequencies is110, first attained at j=209216, frequency230. The unperturbed count is188; the linear mask gives238; its complementary affine mask gives128. Therefore the exact global minimum under these affine raw errors is **128**, leaving 52 spare drivers.

In particular any such ten-coordinate affine corruption PLUS arbitrary further raw flips whose incidence XOR has weight<=52 is safe. For example this permits three additional offsets with at least five binary ones (each has at most16 incidences). The affine result is a structured ten-error guarantee, not arbitrary ten-error tolerance.

## 3. Exact bit-sliced replay

For every endpoint block of length 32768 (last block shorter), pack its preceding 512 top parity bits plus the block into one binary integer, with oldest bit at position zero. The right-edge vectors arise by v←v XOR (v<<1); at each row extract the endpoint bits by shifting right511 and masking to the block. Keep only rows146..511 as nonzero vectors.

To compute all W_k, apply the upper subset-zeta transform on the 512 row-address slots, using ordinary integer addition at each endpoint rather than XOR. A count is stored by bit planes, one bit per endpoint. Addition is the bitwise full-adder:
```
sum_bit = x XOR y XOR carry
next_carry = (x AND y) OR ((x XOR y) AND carry)
```
For each binary coordinate b, for k with that bit absent add the current vector at k|b into k. This computes every W_k at every endpoint simultaneously. Compute the one- and two-flip formulas with ten-bit signed intermediate arithmetic (all final counts are between0 and366). To find a minimum count, intersect the endpoint mask with each zero-valued high bit plane if possible, otherwise retain its one plane and add that bit's weight. The surviving least set bit identifies a witness endpoint. Scalar re-fold checks reproduce all three witnesses given above.

For the affine mask test, initialize the 512 slots to signed +/-1 according to e_r in the band and zero outside; apply the usual sum-and-difference Walsh butterfly using the same ten-bit bit-plane arithmetic, and scan the maximum absolute coefficient. All 32 endpoint blocks were checked. No floating point or sampling was used.

## 4. Sparse cap interpolation

Independently of the fault test, the coarse driver-box recurrence in the preceding note can use a handful of actual cap checkpoints rather than the full profile. Between checkpoints retain the previous cap. On the same million-half-gap prefix:

| cap checkpoints (row, cap) | last unresolved j | maximum signature length among successful j>=147 | maximum bound entering row146 |
|---|---:|---:|---:|
| (0,77),(96,24),(146,1) |249|328|68|
| (0,77),(64,37),(112,15),(146,1) |217|310|57|
| (0,77),(48,46),(96,24),(128,8),(146,1) |212|284|53|
| (0,77),(64,37),(112,15),(128,8),(146,1) |217|310|57|

Thus five cap checkpoints already give a 284-bit local signature after a 213-gap early verifier, and the last extra checkpoint in the last line does not improve those extrema. The cap/reset hypotheses remain substantive.

The converse is worth marking before applying this to an infinite proof: parity alone cannot certify any binary reset in a row with a nonzero bit. For any odd cap B>=5 choose every even-parity positive top entry to be 2 and every odd-parity entry B. The first differences are either0 or B−2, and all subsequent differences are the same scaled binary Pascal array. The earlier parity wall certificate therefore needs a real height constraint, not more measurements of the same parity tape. The positive result here is that the post-reset parity verification is much more fault-tolerant than initially expected, so arithmetic work can concentrate on the height reset itself.
