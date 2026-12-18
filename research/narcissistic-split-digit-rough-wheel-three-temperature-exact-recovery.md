# A cube-root rough wheel collapses the split-digit filter to three temperatures

The [split-digit cooling estimate](https://github.com/eliottcassidy2000/math/blob/2ff95953fda7038ec22366bccb683ed2d17f4ce4/research/fermat-narcissistic-split-shell-logloglog-cooling-and-stable-extrapolation.md) uses the fixed 6-wheel. A different tradeoff uses a growing wheel: **with a cube-root roughness prefilter, no cooling is needed if three exact partition readouts are available**. The tradeoff is a substantially more expensive prefilter; this is not asserted to be a faster prime algorithm.

Write Y=(X+2)^(1/3). Restrict starts n≡5 mod 6, Y<n≤X, to those for which neither n nor n+2 has a prime divisor ≤Y. Twins with start above Y automatically pass. A surviving entry has at most two prime factors with multiplicity, since three factors each >Y would have product >X+2. Remove the surviving squares; this does not remove any twins and ensures that every surviving entry is a prime (two divisors) or a product of distinct primes (four divisors).

For E(n)=τ(n)+τ(n+2)−4 and Q_X(q)=sum q^(E(n)/2) over the retained starts,
```
Q_X(q) = T_{>Y}(X) + A_X q + B_X q².
```
The second and third coefficients count exactly one and exactly two composite positions, respectively. Thus at **any fixed** q>0 whose first three dyadic nodes are admissible,
```
T_{>Y}(X) = Q_X(q)/3 − 2Q_X(q/2) + (8/3)Q_X(q/4).
```
The identity is exact, by evaluating on 1,q,q², and the total absolute weight is 5. Add the twin count for n≤Y to get the complete fixed-wheel count. Asymptotically this correction is O(X^(1/3)), negligible compared with X/log² X. This is an unconditional equivalence between the three-probe aggregate and the twin count, **not** a main-term estimate for the weighted partition functions.

For a single positive read instead, the standard dimension-two upper sieve for n(n+2) gives O(X/log² X) total retained starts. Indeed one can sieve only up to a smaller fixed power X^η: the two excluded classes mod p≥5 give the standard two-form upper-sieve bound; narrowing the wheel only enlarges the set. The needed bound is the same standard Selberg upper sieve used in the [parallel-quadruple reduction](https://github.com/eliottcassidy2000/math/blob/18b975f1572787ac7538ddfabfc41dc9b765d951/research/hardy-littlewood-triangle-deficit-from-almost-all-parallel-quadruples.md), applied to sifted integers with a sufficiently small level rather than insisting on primes. Hence for 0≤q≤1,
```
0 ≤ Q_X(q)−T_{>Y}(X) ≤ O(q X/log² X).
```
Any q→0, however slowly, is sufficient on that scale. With a fixed wheel Fermat's H≈log log X factor records extra small prime factors; here the rough prefilter trades those factors for many divisibility checks. At sqrt(X+2) the analogous prefilter would already certify primality, whereas the cube-root filter still admits products of two primes and both composite coefficients may remain.

More generally for Y=(X+2)^θ with 0<θ<1 fixed, each retained entry has at most K=ceil(1/θ)−1 prime factors counted with multiplicity. After removing squares, Q_X is a polynomial of degree at most 2^K−2. Consequently finitely many fixed temperatures, independent of X, recover the constant term exactly. The main term for the aggregate remains the missing Hardy–Littlewood arithmetic.
