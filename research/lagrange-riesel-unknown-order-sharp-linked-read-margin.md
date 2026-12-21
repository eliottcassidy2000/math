# Sharp numerical order for linked shear reads with unknown clock size

[Hadamard's one-read theorem](https://github.com/eliottcassidy2000/math/blob/deb54f8ff94c72c1a91a047614f9fa2359eebd30/research/hadamard-riesel-primitive-eigenvalue-recovers-unnamed-order.md) is exact, and [Gauss's numerical bound](https://github.com/eliottcassidy2000/math/blob/0ef9613d99f5144400d3ac69afd0f73fcbd35e2c/research/gauss-riesel-two-linked-spectral-reads-stable-shear.md) compares linked reads at fixed order. Allow both orders n,m≤N now, and arbitrary *primitive* sampling frequency in both. The pair (λ_j,λ_(2j)) still distinguishes the order and shear, with uniform separation **Ω(N^−4)** in max norm. The exponent is sharp even on pairs of distinct orders. This does not quantify stability for a *single* read or for unrelated frequencies.

## Treat both close angles together

The two linked values give the sum and product of the two numbers 2cos(2πx), 2cos(2πy); here x,y are distinct reduced fractions of denominator n in (0,1/2), obtained by reflecting angles up to sign and sorting. The analog at the other clock uses X,Y of denominator m. Equality of the unordered fraction pair forces n=m because both fractions are reduced, and it determines the shear up to signs and lane exchange. Let ε be the max discrepancy of the two reads. Differences of the sums and products of the cosine pairs are O(ε), since both linked records are bounded. Consequently the sorted cosine pair differs coordinatewise by at most Cε/G, where G is the internal cosine gap of the first pair: compare the means, then compare squared half-gaps and divide their difference by the sum of both half-gaps.

Two different reduced fractions in these pairs differ by at least 1/N² and their cosine values differ by at least c/N³, since each angle is separated from both endpoints of (0,1/2) by at least 1/(2N). If y−x>1/4, then G is bounded below absolutely, and the desired conclusion follows already at the scale N^−3. Otherwise reflect both pairs about 1/4 if needed, reordering both, so that x+y≤1/2 and consequently y≤3/8. This just changes the sign of the first linked read. In the reflected case the numerators are half integers, not necessarily integers. The basic product-of-sines identity gives
```
 G ≍ (y−x)(x+y),
 |X−x| ≤ C ε/(G x),       |Y−y| ≤ C ε/(G y).
```
The last two bounds hold even if the second pair is not nearby: sin π(x+X) is at least a constant times x for 0<x≤3/8 and 0<X<1/2, and likewise for y and Y.

Write x=b/n, y=c/n, X=B/m, Y=C′/m with integer or half-integer numerators. Then
```
 |bC′−cB| = nm |xY−yX|
 ≤ C nm ε (x/y+y/x)/G
 ≤ C nm ε/[x(y−x)]
 ≤ C′ ε N^4.
```
Here x≥1/(2n) and y−x≥1/n. If ε is less than a sufficiently small multiple of N^−4, the determinant, an integral multiple of 1/4, is zero. The two positive angle pairs are proportional, so their coordinate shifts have the same sign; unless they are identical the change in the sum of cosines is at least one cosine difference, Ω(N^−3). This contradicts the same small ε. There is no cross-order loss in the separation exponent after linking the reads.

## The cross-order lower example is a Pell sequence

Take shear 2 at odd order n and shear 3 at order m, both at frequency 1, where m²−2n²=−1 and m,n grow through (1+√2)^(2j+1). Modulo four n is odd, and modulo three m is nonzero, so both shears are units at all large members of the sequence. The leading quadratic changes are proportional to 5/n²−10/m²=−5/(n²m²). The remaining fourth-order contributions are O(n^−4) for both linked frequencies; hence the two records have discrepancy O(N^−4) with N=m. The Pell equation here manufactures a near-equality of the two scaled angular norms, rather than an exact equality inside one clock. The target is finite spectral identification, not a Riesel covering or an unrestricted prime bound.
