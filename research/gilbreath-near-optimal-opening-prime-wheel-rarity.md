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

A further refinement would retain the midpoint polynomial too. Away from primes dividing its discriminant difference with the endpoint polynomial, its simultaneous nonresidue test removes about three quarters of the classes instead of half. Uniform treatment of the primes dividing that marked difference and the profile count is a separate step. None of the bounds reaches the prime-2 wall.
