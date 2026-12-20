# Genuine prime pair cubes through seven dimensions

Extend [Weil's four-dimensional census](https://github.com/eliottcassidy2000/math/blob/869255428ddee666222f0014eea32584d6c9aa38/research/gilbreath-sixteen-lanes-pair-block-cubes-four-lies.md) to the full 256-mask bank. Same width 16, lag 32, consecutive pairing, and 128 rank/start-prime-residue fibers. An exact segmented sieve through 1,500,000,000 gives:

| Dimension | First terminal prime | Fibers closed | Latest among closed |
|---:|---:|---:|---:|
| 4 | 101514113 | 128 | 796754243 |
| 5 | 192347011 | 128 | 796754243 |
| 6 | 290764547 | 128 | 822177479 |
| 7 | 441098293 | 128 | 968154713 |
| 8 | 610237141 | 126 | 1383659399 |

Only two entries of the 128 by 256 table are absent: (phase, first prime mod 16, zero-based logical mask) = (10,11,78) and (10,13,204). Both have weight four, consistent with the earlier reported partial census. Each other fiber has the full logical word space.

Replay: use the linked segmented sieve at the same inclusive cap 1500000000 and remove the condition w<=4 when creating masks, so slot[h] gives the full logical mask. Store the first hit as before. Extend the terminal statistic's loop through t=8 and count finite fiber cutoffs separately from the maximum finite value. The number of table cells witnessed is 32766 of 32768.

## Sharp budgets

With all sixteen raw sites read and all eight exact zero pair parities supplied, the trusted-XOR budget is exactly t for t=0,...,7 in every fiber. For t=8 it is exactly eight in the 126 full fibers. For a lower bound, use one reported 1 in each of the marked t pairs of a complete t-cube, and zero elsewhere. The entire cube can give that transcript using t lies.

For the upper bound use the linked all-error formula, or check the mixed blocks and the unanimous reported 11 blocks first. If all are logically zero, and there were r mixed and s 11 blocks, at most u=floor((t−r)/2)−s logical 1s remain in the 00 blocks. For u=0 no extra check is needed; u=1 uses parity; u=2 uses four parity-check rows with distinct nonzero labels; u=3 uses the four rows of the extended binary Hamming code of length eight (columns (1,x) for x in F2^3), shortened to the active coordinates; u≥4 uses at most eight singleton reads. This costs at most r+s+2u<=t; reject immediately if the raw transcript is incompatible with zero. This is a finite prime-parity/query statement and says nothing about the integer Gilbreath wall.

## Eight lies on the two punctured cubes

Each incomplete fiber actually needs exactly seven trusted reads at eight lies. The existing seven-cube is the lower bound. For the upper bound let r be the mixed pairs, s the reported 11 pairs, and z=8−r−s. Reject raw transcripts incompatible with zero. When r<8, first verify the r+s bits outside the 00 pairs. If they are zero there can be at most u=floor((8−r)/2)−s true ones on the z remaining bits. Here u<z. Use z−1 relative XORs to force the remaining bits to be all equal; the all-one choice is impossible, for seven checks total. When r=8, every logical word can fit the raw transcript. In each punctured fiber there is exactly one missing mask M. Choose seven checks with common kernel {0,M}; the nonzero candidate is absent by the finite promise. For an untruncated prime fiber, this last step would require a proof that M never occurs, not merely that it has not appeared by the sieve cutoff.
