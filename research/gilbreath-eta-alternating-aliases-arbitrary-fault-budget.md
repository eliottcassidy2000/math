# Alternating unmarked eta aliases at every fault budget

The [four-to-six read analysis](https://github.com/eliottcassidy2000/math/blob/515741d6160f373b466c33f6fdc0aa05ae45fd94/research/gilbreath-eta-first-row-one-erasure-one-lie-and-alternating-alias.md) has an arbitrary-width lower construction conditional on Dickson's prime-tuples conjecture. The underlying integer construction is exact.

Fix k≥1, and take T≥6 even and a multiple of all primes ≤4k. For 0≤j<k put the designated pairs
```
X_j=(y+jT, y+jT+4);
Y_j=(2y+2jT+3, 2y+2jT+5).
```
Their squared gaps coincide, both equal to 8(y+jT+2). Concatenate the pairs to form two increasing 2k-site lists. Their first-row eta gap words agree at least at all k odd positions. On each intervening even position, the ordinary gaps are T−4 and 2T−2, and the corresponding midpoints are y+jT+T/2+2 and twice that value. Consequently those eta gaps differ. The exact agreement set is alternating.

The 4k marked affine forms are jointly admissible. Modulo each prime ≤4k they reduce to the four base forms y, y+4, 2y+3, 2y+5. At 2 choose y odd; at 3 choose y≡1; and at primes ≥5 at most four residues are forbidden. At primes greater than 4k there are fewer marked forms than residue classes. To enforce consecutivity in each list, include every omitted odd position as an additional affine form, and force one separate, sufficiently large prime divisor for each omitted form by CRT. Such a prime can be chosen not to divide the coefficients or any of the nonzero cross-determinants between that omitted form and a marked form: in slope-one rows all roots are integers, while slope-two rows have odd constants and half-integral roots. Distinct forms of the same slope have different roots. This preserves admissibility of the required forms after reparameterizing by the CRT progression. Dickson supplies arbitrarily large parameter values yielding all marked forms prime; the designated composites are then larger than their assigned divisors.

Set k=2e+f+1. With 2k−1=4e+2f+1 fixed consecutive eta probes, the two lists differ at exactly 2e+f positions. Erase f such positions and match each word on e of the rest to obtain a common noisy transcript. Thus on unrestricted prime height, conditional on Dickson, the upper length 4e+2f+2 from adjacent agreement would be optimal wherever the adjacent-inverse hypothesis holds. The lower construction alone asserts ambiguity, not that the adjacent inverse is globally injective beyond the verified 64-bit range.
