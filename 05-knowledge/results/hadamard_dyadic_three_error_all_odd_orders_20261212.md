# The exact three-error one-digit fan count at all odd orders

For the fixed cyclic interval reference frame on n=2m+1≥3 old ports, with all base comparisons read at the binary orientation digit, the optimal number of **additional legal fans to correct three arbitrary wrong bits is ceil(log₂ n)**. Extra-to-extra reads are not needed for the upper bound, and do not improve the lower bound. This extends the [Singer-order construction](https://github.com/eliottcassidy2000/abstract-structures/commit/8f7aaef9814476f4bef70ef6f28fe77d6f6dffd6) to every odd order, using the [complementary-block method for two errors](https://github.com/eliottcassidy2000/math/commit/465f53b041c8c9583b244b4c700cf2583088bc59).

## Make all fingerprints distinct while preserving fan legality

Use r=ceil(log₂ n). Start with the ordered representative list from the two-error construction: for r≥3 take the hyperplane where the first three coordinates have even parity. It selects one word from every complement pair. Order it by cosets of the two-dimensional space of words (a,b,a+b,a,…,a), so each full coset has two ones in every column. Let g₀,…,g_(m−1) be the first m representatives and g_m the next one; the latter exists because 2^r≥2m+1. Put W=the all-ones r-word and f_s=g_s+(s mod 2)W. Give the n ports the fingerprints
```
f₀,…,f_(m−1),  f₀+W,…,f_(m−1)+W,  h=g_m+W.
```
They are all distinct. At n=3 use r=2, g₀=00 and any h not in {00,11}.

It remains to check h is legal, because the earlier construction used its last bit to repair windows. In one column let δ=wt(g₀,…,g_(m−1))−m/2. For m odd the alternating first block of window parities has weight (m+1)/2, and the second block has weight (m±1)/2, so either last bit works. For m even the first block has weight m/2+a₀ (a₀ is its starting parity); from the window recurrence the second block is the g-column or its complement, with bit offset a₀+1+h. If δ=0 both choices of h are valid. If δ=1, the selected two words in the last partial coset share a one in that column; validity requires h=1. If δ=−1 they share a zero, requiring h=0. In either case the two omitted words in the same coset have the opposite bit, because each entire coset is balanced. Thus taking the complement of the next omitted word meets the required last bit in all constrained columns at once. Every resulting cyclic window vector has weight m or m+1; take its complement physically in the latter case.

## Distinct fingerprints give distance seven

Old differences are nonzero even-degree binary edge sets, and every such difference is legal for actual regular tournament boards by the [Euler-orientation realization](https://github.com/eliottcassidy2000/math/commit/3266c0d75555dc3fca546198fe0ce37ecb1f521e). A triangle changes three old bits and, since three distinct fingerprints vary in at least two coordinates, at least four cross bits. For a four-cycle, its two opposite pairs have distinct fingerprints; the cross weight is twice the sum of the two opposite-pair Hamming distances. Thus it also clears distance seven. A nonzero even-degree support of size five or six has a degree-two vertex (otherwise min positive degree at least four would need at least ten edges). Its two neighbors have distinct fingerprints, so some cross column is nonzero. Every cross column has even weight, yielding at least two additional changed bits. Larger old supports already have weight at least seven.

## Lower bound

With fewer than ceil(log₂ n) additional fans, if a fingerprint occurs three times or two fingerprint pairs repeat, the earlier triangle or four-cycle obstruction already prevents correcting two errors, even with extra-to-extra comparisons. The only remaining case is n=2^r+1, where all 2^r words appear and exactly one fingerprint repeats. Choose the two old ports with that repeated word and a third port whose word differs from it in just one bit. Their triangle changes three old and just two cross bits. Extra-to-extra reads remain unchanged: for the sole nonzero cross column its support is the repeated pair, and every extra column sums to zero on that pair. So this difference also fails the distance-seven requirement. The lower bound follows.

I replayed the explicit fingerprint construction through all 129 odd orders from 3 to 259, checking distinctness and every cyclic window count. At order nine the four-bit fingerprints, as integers, can be 0, 2, 6, 4, 15, 13, 9, 11, 12. This certifies an all-order construction by the proof, not by finite extrapolation.
