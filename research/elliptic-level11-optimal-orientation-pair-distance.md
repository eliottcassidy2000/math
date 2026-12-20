# The pairwise arc geometry of equal-price elliptic optima

[Euler's exact defect histogram](https://github.com/eliottcassidy2000/math/blob/9213322a79613352ffc3d5abf067d3636b313237/research/euler-elliptic-critical-price-defect-distribution.md) reads the cost of a *single* optimal orientation. A different question is how far apart two such orientations are on the *same* elliptic point set. The answer is a factorized law, and its support has no holes: at each of the four symmetry levels, every possible Hamming distance in units of |H| occurs, even though the defect costs occupy a sparse frontier.

Use two independent uniform labeled equal-price optima on the odd subgroup of 11.a1, with exact Frobenius and translations by H. Write X for their arc disagreements divided by |H| and B_w(z)=(1+z^w)/2. Define P(z) by comparing interval sign patterns on a twenty-cycle: for each ordered length pair (l,k) in {9,10,11}² and each relative starting shift s mod20, add z raised to the size of the symmetric difference, then divide by 180. Define Q(z) by comparing the 60 pure-five, nonzero-C31-midpoint optimum words of the [signed-cycle replay](https://github.com/eliottcassidy2000/math/blob/fba8ead681dcb0e62203250ec4be984eaf179474/research/elliptic-level11-weighted-optimal-orientation-degeneracy.md), treating their twenty Frobenius classes as bits. Their 3,600 ordered comparisons give coefficients in increasing degree:
```
Q × 3600:
60,160,240,160,200,160,200,160,200,160,200,
160,200,160,200,160,200,160,240,160,60 .
```
This is a small replay: enumerate the twenty one-break choices on each doubling anti-cycle, retain the 60 pairs with two tripling breaks, then count the popcount of the XOR of each pair. No geometric model beyond the marked local point group is used.

With A(z)=B_1(z)² B_3(z)^5 P(z³), the generating functions of X are
```
H=G        A
H=C31      A · B_3^20 · B_4² · B_120²
H=C5       A · Q(z³) · B_30^15 · B_120^15
H=trivial  A · B_3^20 · Q(z³) · B_4² · B_30^15 · B_120^94 .
```
The formula is for actual labeled words, before quotienting by global reversal. Modulo reversal, use distance min(X,W−X) with W=11935/|H|; the uniform labeled distribution projects to the uniform class distribution, so this just folds the same polynomial.

## Proof and full support

In the midpoint-zero sector the pure-five bits are unrestricted; each has weight one. The pure-31 bits are also unrestricted at equal price; each has weight three. The mixed optima are the 60 cyclic intervals with the stated three lengths, each bit of weight three. These factors give A. Disjoint midpoint/difference support adds either the free twenty-bit register or the 60-word corner, both at weight three per bit.

For overlapping support use the independent scalar orbits in the [degeneracy calculation](https://github.com/eliottcassidy2000/math/blob/fba8ead681dcb0e62203250ec4be984eaf179474/research/elliptic-level11-weighted-optimal-orientation-degeneracy.md). An orbit has one sign choice and its physical weight in the normalized units is the product of (ℓ−1) over active prime components ℓ. Indeed at least one shared nonzero component gives a ratio, so changing the difference sign gives a distinct scalar orbit of signed records; after passing to unsigned records the weight equals the size of either signed orbit. With only C5 midpoint allowed the weights are two of 4 and two of 120; with only C31 midpoint allowed there are fifteen each of 30 and 120. With both, add the 77 further orbits of weight 120. Independent fair signs give the displayed Bernoulli factors.

The interval law P contains every degree from 0 through 20: length ten against length ten gives the even degrees by shifting, and length nine against length ten gives the odds. Thus A contains all degrees from 0 to 77, since the two unit bits fill the three residue classes between successive multiples of three. In either proper relaxation a disjoint sector contributes every multiple of three from 0 to 60, giving the interval 0 through 137 before the Bernoulli weights above. The same holds in the unrestricted case. Adding a Bernoulli weight no larger than the current interval length plus one preserves contiguous support, and all remaining weights are at most 120. Hence the claimed full range holds, stopping at floor(W/2) after folding by global reversal.

The cost histogram and this distance histogram are different readouts. The former can agree for two optima even when their actual arc choices differ on many registered curve-point pairs.
