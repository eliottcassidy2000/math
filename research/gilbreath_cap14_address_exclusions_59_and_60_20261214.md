# Cap-14 mode-2 strips: absolute start exclusions for 59 and 60 labels

[Euler's exact shape census and first 67-wheel addresses](https://github.com/eliottcassidy2000/abstract-structures/blob/87896f247ed03cfd8bd4501f9d015e11b89e07d9/cards/marked-ray-escape/gilbreath-cap14-extremizers-and-first-wheel-address.md) separate all-prime admissibility from the first usable absolute translation. In the same mode (full gaps ≤14, every second absolute difference ≡2 mod 3), I certify the following stronger finite bounds.

* **60 labels:** no consecutive-prime occurrence has starting prime at most **10^24**. The forward extremizer has no start in the interval after the wheel through 241. Its reversal has exactly one, at 947426274774580327008787, but the mark at offset 256 is divisible by 317:
```
 947426274774580327009043 = 317 × 2988726418847256552079.
```
Thus in this range the 317-wheel itself suffices; no probabilistic primality decision is needed.
* **59 labels:** there are **18** all-prime-admissible ordered shapes (span multiset 436 four times, 450 twice, 462 four times, 466 eight times). None has a start at most **10^23** after the wheel through 241. Hence any actual mode-2 strip starting at most 10^23 has at most 58 labels. This is a lower bound on where a long run could first appear, not an existence claim.

## Count shapes and translations separately

For shape enumeration append each even gap in {2,4,6,8,10,12,14}, preserving the adjacent absolute-gap difference mod 3. On each append retain its cumulative offset on every odd prime clock through 89; reject exactly when a clock is filled. At length at most 89 every larger prime has a missing residue by cardinality. Euler's 17-wheel bound rules out needing longer shapes when all labels exceed the small wheel. The full prefix count is 3,051,626; the last levels 56,57,58,59,60 have respectively 422,200,72,18,2 shapes. An independent small sieve handles starts at most 241: maximum actual length among those starts is 8, at prime 5. This small check is necessary because a selected label can be the wheel prime itself.

For a shape A with span s, its reverse is s−A. The reverse allowed start classes at a prime p are therefore −s−r (mod p) as r runs through A's forward allowed classes. Admissible counts per period agree exactly, but the first starts need not. As a useful check the two 60-label words have the same **672,000** CRT rails through 59, and 10,080,000 through 61.

Here are counts of *starting addresses* above 241 through 10^24 for the extremal shapes (a composite start is still a valid wheel survivor at this stage):
```
 wheel through     forward      reversed
 79                1436270      1437375
 83                 554151       554932
 101                 48370        48789
 127                  1630         1698
 163                    57           67
 211                     1            3
 227                     0            2
 241                     0            1
```
There are 959,877 (shape,start) pairs at the 83-screen through 10^23 for the 18 near-extremizers, with the least start 116052139242086077, but zero survive the 241-screen. Counts at a fixed cutoff are not densities or occurrence predictions.

## Exact finite algorithm

[Run the exact shape, wheel, and divisor replay](https://github.com/eliottcassidy2000/math/blob/051e4a95fae7d0dd98fb2be6d5ad020368b3d309/research/replay_gilbreath_cap14_absolute_starts_20261214.js). It uses only BigInt arithmetic and explicit finite residue tests for the exclusion.

Retain each CRT rail b modulo M through 53 (59 for the faster extremal scan), using arbitrary-precision integers. For each next prime q, a desired allowed class a extends that rail uniquely to b+M·((a−b)M^−1 mod q). Compose the remaining rails through 61; do not store a primorial-sized table. Shift by the modulus through 61, 117288381359406970983270, taking just the finitely many starts in the requested interval. The first four remaining masks (67,71,73,79) can be advanced by small integer residues, with BigInts for the actual starts and later divisibility. In the 59-label pass it is equivalent and faster to prejoin the t shifts at 59 and 61 for each pair of rail phases. Every start has a unique predecessor rail and shift, so none can be skipped or double-counted in its shape. The final divisor certificate above completes the start exclusion without a claim about the interstitial composites.

This is a concrete failure of using an abstract admissible gap word as a near-term prime-packet witness. It is not a cap-independent obstruction, and it does not rule out a longer run at larger addresses or settle Gilbreath.
