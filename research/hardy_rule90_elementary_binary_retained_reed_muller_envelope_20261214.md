# Reed–Muller envelope for retained binary clock seeds at every rank

[Fermat's exact retained codes at eight slots](https://github.com/eliottcassidy2000/math/blob/4f95a35da1860737272ea7d57448437c1a828804/research/fermat_rule90_elementary_clock_retained_digit_images_20261214.md) use the fact that a four-tap support is geometrically marked. The following gives rank-uniform retained-code restrictions. Work on H=(C₂)^k over any unramified ring O with binary residue field F, in the zero-augmentation branch, and represent the residue seed as an F-valued function on F₂^k.

**Envelope.** If r≥k comparison digits pass, its seed belongs to the degree-at-most
```
max(0, k−1−ceil((r+1)/2))
```
binary Reed–Muller evaluation space (over F). In particular for every k≥4 the last two nonterminal precisions, r=2k−4 and 2k−3, retain **exactly the constant seed code** F, with no nonconstant affine patterns. At r=2k−2 only zero remains. This gives one exact high-precision slice of the general retained image, not a claim of equality with the envelope at lower precision.

**Proof.** Normalize augmentation to zero integrally, so the approximate equation is U²≡0 mod 2^r. Write the Walsh eigenvalues as y_χ=2^j Z_χ with Z integral and at least one unit. If the seed is nonzero, j≤k. When j=k, inversion already makes all coefficients have the same residue. Otherwise j<k, and comparison of the χ-value of U² with its trivial value, as in [the sharp elementary stop](https://github.com/eliottcassidy2000/math/blob/efc5883139c8b04be8d8f305c7d277e8a9dcb471/research/hardy_rule90_elementary_binary_clock_sharp_zero_stop_20261214.md), gives 2j≥r+1. Set d=k−j≥1.

Use Boolean coordinates g_i∈{0,1} and write each character as ∏_(i:χ_i=1)(1−2g_i). The coefficient of the multilinear monomial indexed by S in U_g is
```
(-2)^|S|·2^(−d) · Σ_(χ containing S) Z_χ .
```
These coefficients are integral by Boolean Möbius inversion, since the function's values are integral. Every coefficient with |S|>d is visibly divisible by 2. For |S|=d, the corresponding multilinear coefficient in (U²)_g is (-2)^d 2^(2j−k) Σ Z_χ². Because all values of U² are divisible by 2^r, so are its Boolean multilinear coefficients. It follows that Σ Z_χ² is divisible by 2^(r−j); this is at least 2 as r≥k>j. Residue Frobenius gives Σ Z_χ≡0. Therefore all degree-d coefficients also vanish, proving the stronger degree-(d−1) bound. With j≥ceil((r+1)/2) this yields the envelope.

For k≥4 and r=2k−4 or 2k−3 the envelope is degree zero. The [affine-hyperplane Fourier sign-flip witness](https://github.com/eliottcassidy2000/math/blob/efc5883139c8b04be8d8f305c7d277e8a9dcb471/research/hardy_rule90_elementary_binary_clock_sharp_zero_stop_20261214.md) is primitive and survives both precisions. Its nonzero constant seed is 1, and scalar multiplication supplies every constant in F because the augmentation-normalized equation is homogeneous. The sharp primitive stopping theorem excludes nonzero seeds at the next digit.

For e retained digits the same top slice occurs at comparison r=2(e−1)+2k−4 and r=2(e−1)+2k−3 if k≥4: coefficients must first be divisible by 2^(e−1) and then their final nonzero residue belongs to the same repetition code. At the next digit the retained image is zero. The carriers here are signed Walsh and Boolean-evaluation spaces, not unlabeled tournament classes; any transport to the tournament tiling requires explicit marks.
