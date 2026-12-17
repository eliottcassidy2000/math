# The sharp span-normalized collision interaction polytope

The [connected-interaction expansion](https://github.com/eliottcassidy2000/math/blob/5aa1745394188e306536363d0691151dced6da08/research/gilbreath-wheel-connected-interactions-full-collision-programming.md) identifies the divergent contribution as the reciprocal mass of primes with a shared active veto. With m≥2 mandatory sites and k≥2 named ports, normalize by **log log log S**, where S is the actual span of the offset pattern. Then the set of all possible limiting signed connected interaction profiles is exactly a finite **partition polytope**. This improves the model where each prime was assigned only one collision block: two disjoint collision blocks can carry full strength at the same primes.

For each partition pi of the k named ports define a vector on subsets T with |T|≥2 by
```
v_pi(T)=1 if T is contained in a block of pi, and 0 otherwise.
```
For each admissible pattern with span S write I(T) for its connected log singular-series interaction, as in the linked formula. The possible limits as S→infinity of the vectors
```
((-1)^|T| I(T) / log log log S)_(T)
```
are precisely the convex hull of the v_pi. The claim refers to an admissible offset model, not prime realization or an optimum under prescribed first-drop window controls.

## The upper polytope and the scale

By the [local finite-difference calculation](https://github.com/eliottcassidy2000/math/blob/e7bb97a180131c7292782c0676b708f7bece7e79/research/gilbreath-wheel-all-order-interaction-decay.md), partial collisions and the finitely many small primes contribute O_(m,k)(1) after summation. Among larger primes the leading coordinate is the sum of 1/p over primes with a shared active veto for T. Every such prime divides a port difference, hence divides the product D of all nonzero pair differences; log |D|≤binom(k,2) log S. Primes above log S dividing D have total reciprocal mass at most O_k(1/log log S), by bounding their number by log |D| / log log S.

For each prime up to log S, partition the active ports into classes of equal veto residue and make inactive ports singleton blocks. The same partition controls **all** interaction coordinates. Its weight is 1/p; primes with no active collisions give the singleton partition and can be retained without effect. The prime harmonic sum is log log log S+O(1), so the normalized vector is within o(1) of a convex combination of partition vectors. This uses a bound on the actual span, not a chosen period of an exponent.

## Realize every point, even with all ports in one geometric gap

Choose weights lambda_pi≥0 summing to one. For X→infinity, distribute the primes above a fixed wheel cutoff and up to X into finitely many packets of reciprocal masses lambda_pi log log X+O_(m,k)(1). The [prime harmonic sum](https://doi.org/10.1515/crll.1874.78.46) and a greedy assignment along the ordered primes suffice; the packet boundary error is at most one prime reciprocal. Let M be the product of all primes up to X. Place the first mandatory site at 0, the second at (k+1)M, and any others beyond it at distinct multiples of M. All k ports will be inside that one gap, in distinct M-length intervals.

On the small fixed wheel prescribe every port residue to be zero, ensuring admissibility. At a larger allocated prime prescribe the same nonzero residue for ports in one block of pi, and distinct nonzero residues for different blocks. The fixed cutoff exceeds m+k, so this is possible and no prime beyond the wheel can be completely exhausted. Use CRT modulo M and the chosen distinct interval lifts to make the named ports distinct. The actual span is a fixed positive multiple of M; Chebyshev's estimates give log S=Theta(X), so log log log S=log log X+o(1). The reciprocal tail above X is negligible by the same difference-product bound. The resulting normalized interaction vector converges to the chosen convex combination.

For three ports the exact description includes the inequality that the sum of the three pair coordinates is at most 1 plus twice the triple coordinate, and every pair coordinate dominates the triple coordinate. These inequalities with nonnegativity describe the whole tetrahedral slice with variable triple coordinate: subtract the triple weight from each pair, then allocate the remainder to the three individual pair partitions. With four ports, the two disjoint pairs {1,2} and {3,4} can both have normalized intensity one, while every other coordinate is zero. This is the literal [joint-key distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): admissible marginal correlations do not automatically come from one local partition.

The scale is sharp in particular for any single interaction: its maximal signed value is log log log S+O_(m,k)(1) up to span S as S grows, using the full-collision partition for the lower bound and choosing the largest primorial construction fitting S. Nothing here bounds how often actual consecutive prime blocks realize the required local patterns.
