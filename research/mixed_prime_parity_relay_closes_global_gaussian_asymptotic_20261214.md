# Three controlled weights close the full-denominator Gaussian asymptotic

Let S and Q be the sum and squared sum of the first n prime sheets. **The globally cheapest full-denominator trade has normalized cost**
```
S/2 + sqrt(Q/(2*pi)) + o(sqrt(Q)).
```
The [global lower bound](https://github.com/eliottcassidy2000/math/blob/9a070f5283acf17e71e24d150c3a747be97eb96b/research/mixed_prime_global_gaussian_lower_bound_for_first_primes_20261214.md) was already sharp without denominator parity. The new matching upper bound modifies only the amplitudes on the sheets 2,3,5, not the sheet bank. It forces an odd numerator within O(largest prime) of the Gaussian center; no assertion about unchecked parity of a unit-weight star is needed.

## Two different early schedules, one exact late register

Use the [equal-signed singleton-star cost formula](https://github.com/eliottcassidy2000/math/blob/8f8e56e06c1d64a9df31213b43573a6fcbbd219d/research/mixed_prime_three_cube_optimum_and_four_cube_full_denominator_20261214.md) with positive weights assigned independently to the sheets, each a positive multiple of that sheet. The formula depends only on those weights; equal weights on different sheets are allowed. For a sorted multiset of weights w, let G(z) over F2 count residual heights of fair subsets, where residual means subset sum minus its largest member. Mark a largest *index* in every nonempty subset, so
```
G(z)=1+sum_j prod_(i<j)(1+z^w_i).
```
This is valid even for repeated values. Keep all prime weights other than 2,3,5 identical between two stars. Choose consecutive positive multiples a<b of 30 for the controlled weights and use the two triples
```
I:  a, a, 2b          II:  2a, b, b.
```
All three can be assigned to their original sheets in either version, since all are multiples of 30. The total weight agrees. More importantly their product registers agree over F2:
```
(1+z^a)^2(1+z^(2b)) = (1+z^(2a))(1+z^b)^2 .
```
Thus all terms of G above the last edited weight 2b are identical and cancel in G_I+G_II.

The total weight U of the entries at or below 2b is the same for both stars. No uncontrolled prime equals 2b, which is a multiple of 60. The last term at or below that cutoff in I uses a largest weight 2b; its prefix-product degree is U-2b. In II the last weight v there is strictly smaller than 2b, and its prefix-product degree is d=U-v>U-2b. Prefix degrees strictly increase even for repeated weights, because all weights are positive. Consequently G_I+G_II has leading monomial z^d with coefficient one. No assumption about parity of coincident intermediate subset sums is used.

## Where the full denominator is forced

For integer center c>=0 put L(c)=sum_R min(c,R) over all residuals with multiplicity. The normalized star cost is S'+c-L(c)/2^(n-1), where S' is the new total weight. Full denominator is equivalent to odd L(c). Since the total number of residuals is even, L(c+1)-L(c) modulo 2 is the cumulative residual count through c. Hence
```
sum_(c>=0) L(c) z^c = z G(z)/(1+z)^2       over F2.
```
Each L(c) is ultimately constant, of parity equal to the smallest weight: weight w_i contributes to the total residual sum in exactly 2^(n-1)-2^(i-1) subsets. The two stars have the same smallest weight for large n (it is the first uncontrolled prime). The difference of their L-series is therefore a polynomial; by the leading term calculation its degree is d-1 with coefficient one. **Exactly one of the two stars has full denominator at c=d-1.** Only that star is used; the mod-two cancellation does not represent subtracting physical trades.

## Keep the cost at Gaussian scale

Let P be the largest sheet prime. In the uncontrolled prime list, find the first prime at which the cumulative sum reaches S/2. Choose 2b to be the first multiple of 60 at or above it and a=b-30. For large n these are positive and all controlled weights are O(P). The sum of uncontrolled weights through 2b differs from S/2 by O(P): rounding the cutoff introduces at most 60 additional positions. Thus U=S/2+O(P), v=O(P), and the forced eligible center is c=S/2+O(P). The modified total is S'=S+O(P). For the two stars, the largest selected weight is O(P), and their centered signed subset sums differ in mean absolute value from the original prime sum by O(P), by coupling all the same bits.

In detail, with R the fair residual, the cost identity is S'-E R+E|c-R|. Writing R as the fair subset sum minus its maximum shows that the chosen cost equals
```
S/2 + E|sum_p eps_p p/2| + O(P).
```
For the first n primes, P=o(sqrt(Q)); the standard central limit and uniform integrability give the announced upper bound. Combined with the unrestricted lower bound this closes the full-denominator Gaussian asymptotic. It does not claim the finer third term for these banks. The same parity relay works for diffuse banks containing any three fixed sheets, replacing 30 with their product. The [exact replay](./mixed_prime_parity_relay_closes_global_gaussian_asymptotic_20261214.js) checks the leading degree and forced bit from ranks 8 through 240.
