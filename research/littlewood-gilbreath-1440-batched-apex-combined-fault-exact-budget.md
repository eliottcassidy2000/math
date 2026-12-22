# The 1440 apex batch has exactly the systematic binary code budget

For m windows from the [exact 1440 six-phase witness](https://github.com/eliottcassidy2000/math/blob/70d39243edb0057190548d4aa3845aeb53cedad1/research/gilbreath-1440-witness-152-states-six-phase-reads.md), we want only their apex bits. The encoder sees all switch words and adds r binary check coordinates. Across all six phase reads per window and the r check bits combined, allow t unknown wrong reports and e announced erasures. The exact minimum r is precisely the minimum redundancy of a (possibly nonlinear) systematic binary code on m message bits of minimum distance 2t+e+1.

In particular for one wrong report plus one announced erasure, the exact budget is the least r such that
```
m+r <= 2^(r-1).
```
Thus one apex needs 3 check bits, four apices need 4, and eleven need 5. This is a global fault budget, not one fault of each type per window.

## Transfer in both directions

The [single-window apex study](https://github.com/eliottcassidy2000/math/blob/eae1cdf6eec2a4a075e55bd8aed501a6680109c2/research/euclid-gilbreath-1440-apex-readout-versus-word.md) gives a pair of successful phase tapes at distance one with opposite apex. For a concrete choice, words 0 and 1 have this property in the published replay (recheck the two six-coordinate lists). Restrict all windows to that same pair, independently. Then the phase distance on these 2^m inputs is exactly Hamming distance on the binary apex vector x. Any checksum restricted to these inputs is a systematic binary code (x,c(x)); if its distance were below 2t+e+1, two distinct apex vectors could lead to the same received tape by erasing up to e differing sites and splitting the remaining discrepancies among the two sets of at most t wrong reports.

Conversely, store the checks of any such systematic code on the apex vector alone. For arbitrary successful phase tapes, each differing apex forces at least one phase-coordinate difference in that window. Therefore their combined distance is at least the distance of the systematic codewords, which guarantees unique recovery of the apex vector. Distinct switch words of the same apex need not be separated. This combines the [partial-batch clique/Hamming reduction](https://github.com/eliottcassidy2000/math/blob/dab175e4f12c7fbfec55ba90e797dcbba8d3eb45/research/erdos-1440-almost-full-window-erasure-exact-prefix-law.md) with the combined phase/checksum fault model rather than a trusted checksum.

## Exact mixed one-plus-one formula

For min distance four, puncture any one binary coordinate of the systematic code; the resulting size-2^m, length-(m+r−1) code has distance at least three. Its radius-one balls are disjoint, giving 2^m(m+r)<=2^(m+r−1). No linearity is needed.

For the converse choose m+r distinct columns (1,v) with v in F_2^(r−1), including (1,0) and (1,e_i) for i=1,...,r−1 as the r check columns. These are linearly independent. The nullspace has distance at least four: no weight one or three since the first row is all ones, and no weight two since the columns differ. The remaining m coordinates are free message coordinates. This is the shortened extended Hamming construction, with the two-sided distance reduction proving it optimal for apex recovery in the phase fixture.

Nothing here claims that the guarded synthetic windows are realized by consecutive primes.
