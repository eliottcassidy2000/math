# Pell triples double the admissible cold-delay slope again

For every sufficiently large full even gap cap B, there is an all-prime-admissible finite offset pattern whose consecutive half-gap differences start with at least 2B−O(√B) ones, then a first value ≥4 congruent to 1 mod 3. The constant is absolute but huge. This improves the [one-mountain B−34 construction](https://github.com/eliottcassidy2000/math/blob/02c902f3f94fd06c05511908d89b51217b389d9d/research/heraclitus_gilbreath_quadratic_mountain_cold_delay_near_unit_slope_20261214.md), using the two quadratic images of the [triangular ramp](https://github.com/eliottcassidy2000/math/blob/68ece150f570d6ce11359801e8a5179119af23f2/research/gilbreath_quadratic_cold_prefix_linear_cap_20261214.md). It is an admissibility construction, not an unconditional occurrence as consecutive primes or a bound for the actual wall.

## The two-mountain pattern

Let positive integers a<b<c obey a²+c²=2b², and put S=2(b²−a²). One period of half-gaps is a,a+1,…,b,…,a+1 of length 2(b−a); its full gaps sum to S. Take two periods, then append one half-gap t≤b with t≥a+5. All 4(b−a)−1 comparisons prior to the append equal 1, and the new comparison is t−(a+1). All offsets are even, so 2 is covered by the omitted odd residue class.

Modulo an odd prime p the offsets before the append lie in four sets
```
A+Q, S+A+Q, C−Q, S+C−Q
A=−(a−1/2)², C=S+(a+1/2)²,
```
where Q includes zero and all squares. Indeed the n ascending partial sums are n(2a+n−1); counting backwards k steps from the end of a period gives S−k(2a+k+1). The three possible differences between centers of opposite signs are 2u²+1/2 for u=a,b,c. At p≡3 mod 4 none vanishes, since 4u²+1 cannot vanish. At p≡1 mod 4 opposite signs are equivalent and any coincidence is harmless. Thus the 3-term arithmetic progression of squares prevents *all* harmful collisions between the two translated sets of triangular charts. This is the same norm obstruction as for a circle containing a nonzero `(2u,1)` vector modulo an inert prime.

## At least one residue survives every prime

For p>4096, merge equal centers and keep one corresponding sign ε_i. Avoiding the sets requires ε_i(x−center_i) to be nonsquare and nonzero for all i. The number satisfying all conditions is at least (p−17√p)/16−4>1. To see this, expand the product of (1−χ(ε_i(x−center_i)))/2 and subtract up to four at the centers. Distinct centers make every nonempty product squarefree. The [Weil character-sum estimate](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) gives zero for singletons and error bounded by (j−1)√p for a j-factor product. With four centers the total unnormalized error is (6+8+3)√p; with fewer it is smaller and the denominator at most 16. The single appended offset cannot fill all surviving residues.

Let M be the product of all odd primes ≤4096. Require a≡b≡1 and t≡0 mod M. Then S=0 at all these primes and the two periods collapse to one positive and one negative square set, separated by δ=5/2. The appended offset 2S+2t=0 was already present. At 3 the residue A+2 is missed; at 5 the two images agree because δ=0 and −1 is a square. For p≥7, δ≠0 and the opposed-square complement count (p−2−χ(−1)+2χ(δ))/4 from the one-mountain proof is ≥1.

## Supply the parameters

Powers of 3+2√2 multiply 1+√2 to give c₀+b₀√2 of norm −1. A positive power is the identity in the finite unit group mod M; use only its iterates. Then c₀,b₀≡1 mod M, with b₀ growing by a fixed bounded factor between iterates. For B large take the greatest such b₀≤√B, so b₀≍√B, and take the greatest λ≡1 mod M with λ b₀≤B/2. Set (a,b,c)=λ(1,b₀,c₀). This makes a=O(√B) and B/2−b=O(√B). The smallest multiple t of M at least a+5 lies below b for large B and gives t−(a+1)≥4 and ≡1 mod 3. Hence the cold prefix has length 4(b−a)−1=2B−O(√B).

Checked the period formula, containment in the four charts, and absence of opposite coincidences at p≡3 mod 4 on four explicit scaled/unscaled triples (1,5,7), (1,29,41), (3,15,21), (2,58,82), at every odd prime below 5000 (2672 triple-prime pairs). These check the geometry, not occurrence of real prime strings.

## Transfer and boundary

Repeating k identical mountains with this certificate would require the values a²+j(b²−a²) for j=0,…,k to be squares; k=3 demands four distinct integer squares in arithmetic progression. This rules out extending this particular square certificate to three periods, not longer admissible delays by another construction. A broader test replaces the square demand by the actual necessary collision avoidance condition: every prime factor of each 4[a²+j(b²−a²)]+1 must be 1 mod 4 (it is not enough for the integer merely to be a sum of two squares if an inert prime occurs to even exponent). The actual-prime bottleneck is to discriminate long locally admissible cold words from words realized by consecutive primes, not to improve decoding of a fixed finite bank.
