# Row 73 six-digit report code: exact small distances through 12

Combine the [64-clique reduction](https://github.com/eliottcassidy2000/math/blob/921eaa588490ba42594ba45e12397ae9eeaf6871/research/heraclitus-gilbreath-row73-nonlinear-physical-digit-premium.md) and the [Hadamard law from distance 15 onward](https://github.com/eliottcassidy2000/math/blob/f37de0ae7928d4eae548c1a0f55e49179c7710eb/research/riemann-gilbreath-row73-six-digit-nonlinear-distance-law.md). The bounded-distance literature closes the remaining cases through 12:

| d | Minimum nonlinear reports |
|---:|---:|
| 1 | 6 |
| 2 | 7 |
| 3 | 10 |
| 4 | 11 |
| 5 | 13 |
| 6 | 14 |
| 7 | 17 |
| 8 | 18 |
| 9 | 21 |
| 10 | 22 |
| 11 | 25 |
| 12 | 26 |
| 13 | 28–29 |
| 14 | 29–30 |

This table is a consequence of existing coding results, not a new code bound or a physical-input fault guarantee. Adjacent distances obey L(64,2a)=L(64,2a−1)+1 by extension with an overall parity bit and, conversely, puncturing. For even distances the proofs are:

* 2: opposite endpoints of each edge in a fixed coordinate cannot both occur; parity attains half the cube.
* 4: at odd counterpart distance 3, length 9 fails by counting 64 disjoint radius-one balls of size 10. Length 10 is the five-times shortened 15-bit Hamming code, and parity gives length 11.
* 6: the [Best–Brouwer–MacWilliams–Odlyzko–Sloane paper](https://neilsloane.com/doc/Me54.pdf) gives A(13,6)=32 and recounts the explicit 64-word length-14 code of Stevens and Bouricius.
* 8: six shortenings of the extended Golay code give 64 words at length 18; length 17 was bounded by 37 already in [Best et al.](https://neilsloane.com/doc/Me54.pdf). The 18 result is revisited in [Östergård's Golay optimality paper](https://research.aalto.fi/en/publications/the-sextuply-shortened-binary-golay-code-is-optimal/).
* 10: length 21 is ruled out by A(21,10)<=47 in [Gijswijt–Mittelmann–Schrijver](https://arxiv.org/abs/1005.4959). [Östergård's 64-word length-21 distance-9 code](https://doi.org/10.1007/s10623-004-1723-3), extended by parity, gives length 22.
* 12: the same [quadruple-distance bound](https://arxiv.org/abs/1005.4959) gives A(25,12)<=55. Extend the [65-word length-25 distance-11 code of Ota–Osa–Harada](https://arxiv.org/abs/2610.11609) with parity and take any 64 words, giving length 26.
* 14: use the 64 affine linear functions on F_2^5 (length 32, distance 16), punctured twice. The lower bound is 29: were a 64-word code available at length 28, its normalized sign vectors would have pairwise inner products in [−1,0]. The sum of all Gram entries is nonnegative, hence their negatives off the diagonal sum to at most 64; their squared sum is also at most 64. Cauchy–Schwarz gives rank at least 64^2/128=32, impossible in dimension 28.

Thus the full nonlinear length question in this finite row-73 model reduces to **one unresolved yes/no case in this audit: A(29,14) >=64**. A bound for linear codes cannot decide this claim about arbitrary Boolean reports. No assertion is made here that the isolated packing question has not been resolved in work outside the sources checked.
