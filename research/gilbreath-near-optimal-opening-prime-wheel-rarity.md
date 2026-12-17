# An unconditional rarity bound for near-minimum 5/4 prime openings

The [5/4 stability theorem](https://github.com/eliottcassidy2000/math/blob/82891b8307812dade97341368229a98aa596153b/research/gilbreath-opening-gate-five-fourths-span-stability.md) forces a long constant increment stretch in any near-minimum opening. The [all-wheel construction](https://github.com/eliottcassidy2000/math/blob/82557bb45f6c483fb0c631f821e0e75718240496/research/gilbreath-dyadic-opening-gate-fully-admissible-sharp-span.md) shows that such a stretch need not be ruled out by any one wheel. Nevertheless satisfying all the small wheels is unconditionally rare.

Fix C. Among prime starts in [X,2X], consider blocks of N consecutive gaps with the strict alternating, increasing-magnitude opening gate and span at most (5/4)N²+C N. For X sufficiently large and 1≪N≤√X/10, their fraction is at most
```
O_C(N³ log X · 2^(-π(z))),
z = floor(min(c_C N, (log X)/4)),
```
for a sufficiently small constant c_C>0. In particular this is o(1) uniformly whenever
```
(log log X)(log log log X) << N ≤ (log X)^A
```
for any fixed A, with the lower << interpreted as a ratio tending to infinity. At N comparable to log X the fraction is exp(−Ω_C(log X / log log X)). This bound does not replace an existence search and does not exclude all openings; it is for the linear-excess class.

## Reduction to few candidate quadratic stretches

Take the middle half of the pair transitions in the stability theorem. It has only O_C(1) exceptions to successive low half-gaps dropping by one and high half-gaps rising by two. Hence there is an uninterrupted stretch of at least c'_C N pairs, starting and ending in that middle half. Truncate to a common length q=floor(c'_C N), reducing the constant if needed. At its first pair, both half-gaps L,H are O_C(N): there are Ω(N) later high gaps in the full block, each at least H, and their total is ≤(5/4)N²+CN. The low value is below H. Thus there are O_C(N²) possible initial pairs L,H, even before using their residues.

If Y is the first prime of that stretch, the pair endpoints are
```
Y + j² + (2(L+H)−1)j,     0≤j≤q.
```
This endpoint sequence is the same whether the low or high gap comes first inside each pair. We can ignore the intervening primes for an upper bound. All Y lie in [X,3X] by the assumed span bound and N≤√X/10. For each Y and profile, at most N original consecutive-prime starts could have yielded it, since their ordinal separation from Y is at most N. This last factor uses consecutivity; counting arbitrary sorted prime subsets would not justify it.

## A product bound rather than a probabilistic independence assumption

For each odd p≤z, the range of j contains a full residue system. Since Y≥X and p<X, every endpoint is greater than p. The discriminant (2(L+H)−1)²−4Y must therefore be a nonresidue mod p, which leaves exactly (p−1)/2 classes for Y. A zero discriminant is not allowed: its single root is still seen in the full set of j residues. The Chinese remainder theorem multiplies the class fractions, giving at most 2^(1−π(z)) over the odd primes. The product P of these primes is ≤X^(1/2) for large X, since θ(z)∼z and the cap is (log X)/4. An interval of length 2X contains at most (2X/P+1) representatives of each allowed class, hence at most O(X)·2^(−π(z)) admissible Y for a fixed pair L,H. Multiplying by the candidate profile count and the ordinal-start factor, then dividing by π(2X)−π(X)≫X/log X, proves the bound. Only elementary consequences of the prime number theorem and exact local avoidance enter.

For the stated density conclusion, π(z)≫z/log z, which dominates log log X when z grows faster than (log log X)(log log log X), whereas log(N³ log X)=O_A(log log X). This is compatible with full wheel admissibility: there are admissible classes, but their fraction shrinks exponentially in the number of tested primes.

The next section retains the midpoint polynomial too and averages the primes that divide the marked difference. None of the bounds reaches the prime-2 wall.

## Keeping both quadratic tracks gives a quarter-density wheel

The midpoint polynomial improves the exponential base. The refined bound, with the same range and z, is
```
O_C(N³ log(2N) log X · 4^(-π(z))).
```
For a low-first block the midpoint polynomial is Y+2L+j²+(2(L+H)−3)j. For high-first it is Y+2H+j²+(2(L+H)+3)j. Their respective discriminant differences from the pair endpoints are δ_−=8(1−2L−H) and δ_+=8(1+2L+H). Both are nonzero and O_C(N). At every p≥7 with p≤z, both tracks traverse a complete residue system by the choice of c_C. If p∤δ, the [exact simultaneous nonresidue count](https://github.com/eliottcassidy2000/math/blob/82557bb45f6c483fb0c631f821e0e75718240496/research/gilbreath-dyadic-opening-gate-fully-admissible-sharp-span.md) is (p−3+χ(δ)+χ(−δ))/4 ≤ p/4. At a prime dividing δ the local fraction is at most 1/2. Omitting 2,3,5 changes the product only by an absolute constant. Thus the CRT fraction is at most O(4^(−π(z))·2^ω(|δ|)) for a given orientation and ordered pair L,H.

This divisor penalty can be summed over the profiles rather than bounded by its worst value. For each δ/8 there are O_C(N) ordered pairs giving it, and Σ_(n≤cN)2^ω(n) ≤ Σ_(d≤cN)floor(cN/d) = O_C(N log(2N)), by counting squarefree divisors and then dropping the squarefree condition. Hence all profiles together contribute O_C(N² log(2N)) in divisor weights. The interval endpoint factor and the O(N) possible original starts per marked stretch are unchanged. This proves the quarter-density bound without modeling any statistical independence of nearby primes.

The two bounds are complementary at small z, where the original estimate need not pay the logarithmic divisor weight. At growing z the refined estimate captures both quadratic tracks and discounts only the explicitly exceptional primes. It remains a rarity theorem, not an exclusion of the near-minimum shape.
