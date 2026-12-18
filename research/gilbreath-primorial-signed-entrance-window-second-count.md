# The signed primorial entrance window and its second logarithmic coefficient

The [extremal-lift classification](https://github.com/eliottcassidy2000/math/blob/4b1ddd21d8083a13d7789ce64631060aade935d6/research/gilbreath-primorial-peak-extremizers-minimum-drift.md) gives the exact first feasible peak and minimum drift. The next few hundred height units can also be resolved. Each sign turns on at a specific integer peak, and once present its least drift for each denominator never changes in this window. This gives the second term of the fixed-peak phase count, which does see the sign-specific drift charge.

Let P be the kth primorial, p_k>600000, Q=P/2. Fix a weight-two mask, and put m=30 if the flat 7-wheel is not saturated and 210 if it is. For weight six use the complement and swap the sign labels. Put q∈{1,3} with (m/2)q≡Q mod 4. Throughout the window from P/4 to P/4+500, among phases with at least k denominator primes, the exact entrance book is
```
sign    first peak Y                  least h for denominator b
 +      P/4 + 3m q/4                  m q · b
 −      P/4 + m(4−q)/4                m(4−q) · b
```
The only denominators are those with radical P, and the numerator of a reduced phase is exactly ±1. For weight four use the window from P/2 to P/2+500: both signs begin at P/2+3 with h_min=6b.

**Proof.** The [primorial block-sum gap](https://github.com/eliottcassidy2000/math/blob/08db8840d9ca6e6ae5642c988a3b2093b2809c9c/research/gilbreath-exact-primorial-peak-transition-heights.md) still excludes every other block sum in the entire width-500 window: its gap divided by eight is larger than 500 at the stated cutoff. Thus the support is P and the block sums are respectively 2P and 4P. The height excess bounds |δ|≤2000. All primes dividing nonzero δ therefore divide P; they cannot survive in a numerator of a fraction whose reduced denominator has radical P. Consequently h=|δ|b. For weight two, δ=mt with t≡q mod 4. In each sign, the peak increases with |t|; so does the drift, for any fixed b. The least choices t=q and t=−(4−q) give the displayed thresholds and drifts. At weight four the least signed choices are ±6. Every denominator with radical P works at the prescribed heights: its primes are flat, all the rest are above the uniform Weil cutoff.

## Second term, including the actual drift charge

Write a_i=log p_i, W=∏a_i and A=Σa_i=log P. For any set S of signs admitted by the peak, let c_s denote the per-sign drift multiplier from the table (c_s=6 at weight four). With T=log X and X→∞ at fixed k,Y, the number of distinct phases with k denominator primes and h≤X is
```
|S| T^k/(k! W)
 − [ |S| A/2 + Σ_(s in S) log c_s ] T^(k−1)/((k−1)! W)
 + o(T^(k−1)).
```
If all masks are allowed rather than one fixed mask, take for each sign the least c_s among the activated table rows; both signs attain c_s=30 at the all-mask first peak by complementation. This formula counts the part of degree k. A count *including* smaller prime supports can receive another term of order T^(k−1), and is not asserted to have the same second coefficient.

To prove the expansion, count positive exponent vectors with Σa_i e_i≤t. For k=2 the floor sum over e_1 has total fractional parts (1/2+o(1))floor(t/a_1), uniformly in the initial phase t/a_2, because a_1/a_2 is irrational. Uniformity follows by the geometric-series bound on each nonzero Fourier mode of the irrational rotation and approximation of the sawtooth from above and below. The unfloored linear sum gives t²/(2a_1a_2)−t/(2a_2)+O(1), yielding the second coefficient −(a_1+a_2)/(2a_1a_2). Then sum the (k−1)-dimensional expansion over the last exponent n≥1. For integer m≥1, summing (t−a_k n)_+^m gives t^(m+1)/(a_k(m+1))−t^m/2+O(t^(m−1)). The boundary term supplies −a_k/2 in the new coefficient. The accumulated little-o is o(t^(k−1)) by splitting off a fixed-width tail. Finally in each sign replace t by T−log c_s and add. All limits here fix the primorial support: no uniformity in growing k and no claim about actual prime-run frequency.
