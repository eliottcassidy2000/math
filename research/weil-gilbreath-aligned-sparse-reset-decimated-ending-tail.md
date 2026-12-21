# Aligning the sparse height reset with its own decimated parity tail

[Hadamard’s sparse strict marks](https://github.com/eliottcassidy2000/math/blob/6537c92266c925ee951bf1a0ad6d105ed333c4f4/research/gilbreath-sparse-shell-height-reset-and-downset-lane-certificate-million.md) certify new reset rows 20,185 and 156,364. Their original cheap tail uses row 146; it cannot be glued to the later resets without checking dates of the marked reads. Here are aligned banks for the two later rows, on the same million-gap panel. The theorem certifies a tail of endpoints, not the early part from the sparse certificate alone.

With initial cap 77, no right-edge fold can exceed 77 before the selected reset, because |x−y|≤max(x,y). In the binary phase it suffices to find 76 odd drivers. For stride L dyadic, order a on the sampled prime endings p_j,p_(j−L),… is exactly the single driver at depth aL−1 by [Lucas decimation](https://github.com/eliottcassidy2000/math/blob/0b4c56fa9e68edcf35ab40cf10e70e610346b63d/research/lagrange-gilbreath-decimated-prime-endings-224-read-receipt.md). Count only a≥ceil((R+1)/L) when using reset R. For K labels the bank first fits at j=(K−1)L. The table takes the least K for which all endpoints where that bank fits, through 1,048,575, have 76 paying drivers. The least-K criterion allows the first eligible endpoint to move with K, so also report the cutoff and witness.

| reset R | stride L | ending labels K | first eligible j | least paying count | witness prime p_j |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20185 | 128 | 375 | 47872 | 76 | 1444463 |
| 20185 | 256 | 300 | 76544 | 76 | 6663487 |
| 20185 | 512 | 266 | 135680 | 76 | 2296117 |
| 20185 | 1024 | 247 | 251904 | 76 | 4932017 |
| 156364 | 512 | 522 | 266752 | 76 | 11679329 |
| 156364 | 1024 | 372 | 379904 | 76 | 6082001 |
| 156364 | 2048 | 295 | 602112 | 76 | 12559609 |
| 156364 | 4096 | 251 | 1024000 | 79 | 16025803 |

Thus **77,069 named row-value bits + 300 ending labels per late endpoint** works with reset 20,185 and stride 256, from endpoint 76,544. Or **8,987 named row-value bits + 295 ending labels per late endpoint** works with reset 156,364 and stride 2,048, from endpoint 602,112. The row-value bits are a shared panel-wide height certificate; the ending-label reads in the table are per endpoint. The parity tape used to validate the height certificate is a separate input. The 251-label case at stride 4,096 has a larger count margin only because the eligible range then has shrunk to the last 24,576 endpoints. None of the rows relies on the true row-146 reset for the verifier on its stated tail.

For exact replay sieve primes up to 16,290,089, initialize bitset A(j)=(p_j−1)/2 mod 2 for 0≤j<1,048,576, and start nine binary count planes at zero. For a=0,1,… add bitset A to the count planes on j≥aL exactly when a≥ceil((R+1)/L). Check for a paying count below 76 among those j. At each a then update A ← A XOR (A shifted left by L positions), preserving the old right-hand side. A second scan of the first passing count planes gives the extremal witness and the minimum. Minimality for each stride follows by checking every smaller a+1 for which 76 reports are even available.

This is a gluing result for finite certificates. The [shared-source tensor](https://github.com/eliottcassidy2000/math/blob/f09153776de0e061a213953250e9bf752b50e83c/research/weil-odd-prime-gilbreath-two-apex-lucas-carry-tensor.md) requires us to identify which physical queries are shared versus per endpoint. [The earlier height-conditioned hybrid](https://github.com/eliottcassidy2000/math/blob/2288117dc3747757b4a7a27c1bca418c5e9fcfe7/research/weil-gilbreath-joint-height-decimated-ending-82-tail.md) is the complementary trade where more endpoint-specific height information shortens the tail rather than delaying its start. [The joint one-fault result](https://github.com/eliottcassidy2000/math/blob/8bb3094ef0e1cf6200ea2d0bf2bef01cdb3f3ec3/research/heraclitus-gilbreath-one-fault-joint-height-suffix.md) is a reminder that, in a fault variant, the same underlying bad source bit must be carried through both components. No uniform arithmetic reset, prime-gap bound, or leading-wall proof follows.
