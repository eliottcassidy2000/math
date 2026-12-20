# Short divisor witnesses settle more of the odd half of the 110 rail

Let q=110j+53 with j positive and odd. The [nine-digit rail](https://github.com/eliottcassidy2000/math/blob/79187ce5de4be4cbd6bd042e182bffebf2a9bfc2/research/pascal-period-nine-affine-rails-and-sum-lattices.md) gives a sum 8(19j+9); it established the exact full lattice on even j. On the odd half, write g for the tied-sum lattice generator and d=8 gcd(j,3). Then:

* If j≡1 mod 7, **g=d**, without any other condition.
* If 9 does not divide j, then **g=d** provided j is not 3 mod 8 or j≡1 mod 3.
* More generally g/d divides 3·2^{min(v₂(19j+9),max(0,v₂(q+1)−3))} when 9 divides j, and divides the same power of two without the factor 3 otherwise. The exponent here is nonnegative.

## A marked factor that removes both extra primes

The [period-seven proof](https://github.com/eliottcassidy2000/math/blob/f990b1aac8b6c329e47de364c327e314c7ca23c5/research/euler-pascal-period-seven-ties-composite-4q-minus-1.md) constructs a tie from (4b+1)(4c+1)=1−4q with merged digit q. The same identity constructs it in composite odd bases too; primality was only needed for the converse. If q≡2 mod7, use b=−2 and c=(q−2)/7. Their sum with q is 8(q−2)/7. This is always exactly divisible by 8 in the 2-adic sense. If 9 divides j, then q≡−1 mod9, so q−2 has 3-adic valuation exactly one; the divisor witness strips an extra factor 3 as well. On this rail q≡2 mod7 is equivalent to j≡1 mod7.

For completeness, a concrete seven-word in either case is (h,0,h,0,1,b,c), h=(q−1)/2; the two contractions merge h+h+1=q. The entries lie in range since c≤h, and at the base sizes used here b=−2 is legal. If q≡1 mod3, take b=−1,c=(q−1)/3 instead. Its sum 4(q−1)/3 has exactly three factors of two because q≡3 mod4 on the odd half of the rail. This base condition is j≡1 mod3.

## What the two standard witnesses leave

As in the rail note, any odd divisor of g must divide 72, and the rail sum excludes 9 unless 9 divides j. For odd j the shear witness is S_D=−(q+1)(q−3)/4. When q≡7 mod8 its 2-adic valuation is exactly v₂(q+1); in the other class use q²−1 instead. For j≡1 mod4, q≡3 mod8, so q²−1 has v₂=3. For j≡7 mod8, q≡7 mod16 and S_D has v₂=3. These cover all odd classes except j≡3 mod8. Combining them with the marked factorizations proves the assertions, using the [all-period 8/24 lower divisor](https://github.com/eliottcassidy2000/math/blob/cf3e56cd851fde29b88b48b14e34190bbdaf3c4d/research/euler-pascal-all-odd-tied-sums-mod-24.md). This is not a claim that all the remaining odd classes have strict extra divisibility, or a statement about prime adjacency.
