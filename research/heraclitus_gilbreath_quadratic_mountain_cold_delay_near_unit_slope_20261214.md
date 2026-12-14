# A quadratic mountain doubles the cold-delay slope

Gauss's [ascending triangular construction](https://github.com/eliottcassidy2000/math/blob/68ece150f570d6ce11359801e8a5179119af23f2/research/gilbreath_quadratic_cold_prefix_linear_cap_20261214.md) has one cold comparison per two units of full gap cap, up to a constant. A single reversal doubles that rate. For every even cap B sufficiently large there is an all-prime-admissible mixed strip with **at least B−34 cold comparisons before the first hot entry**.

Use gaps 2,4,…,2b,…,4,2,10, with just one occurrence of 2b. Choose b≥5, b nonzero mod 3, b=±1 mod 5, and b in {0,3,4} mod 7. The first 2b−2 half-differences are 1, and the last is 4. The full cap is 2b. The allowed classes of b mod 105 are 4,11,14,31,46,49,56,59,74,91,94,101, with cyclic maximum spacing 17. Hence the greatest allowed b≤B/2 is at least B/2−16 for every sufficiently large even B.

## Two opposed quadratic images

The ascent offsets are n(n+1) for 0≤n≤b. The descent offsets are 2b²−k(k−1) for 1≤k≤b, including the shared peak. Thus modulo an odd prime p the cold offsets are contained in two sets of the form c₊+Q and c₋−Q, where Q includes zero and all squares, c₊=−1/4, and c₋=2b²+1/4. The hot append is the extra offset 2b²+10. Let δ=c₋−c₊=(4b²+1)/2.

The number of residues missed by the two **full** quadratic images counts x for which x and δ−x are both nonzero nonsquares. For δ≠0 this number is
```
(p−2 − χ(−1) + 2χ(δ))/4.
```
Indeed expand the product of the two indicators (1−χ(x)−1_{x=0})/2. The quadratic cross-term sums to −χ(−1). This follows by counting y²=x(x−δ): factoring (2x−δ)²−(2y)²=δ² gives p−1 pairs because δ≠0. If δ=0 can occur, then −1 is a square (since 4b²=−1), and the two images coincide, leaving (p−1)/2 holes.

For p≥11 there are at least two holes whatever b. At 5 our class forces δ=0, leaving two holes. At 7 our classes force χ(δ)=1, again leaving two holes. One extra hot label cannot fill those sets. At p=3 the ascent and descent both lie in {0,2} because b is nonzero mod 3, and the new offset 2b²+10 is 0 mod 3. At p=2 every offset is even. This proves admissibility at all primes, even when the two full images overcount the residues actually seen on a short strip.

The first-hot front retains the same height as in the one-sided construction. The gain comes from reusing the gap range after reversing the slope, not from moving the front faster. This is not a bound or a realization on the actual prime tape. Explicit offset masks were checked for the 68 choices b in [5,599] in the stated classes.
