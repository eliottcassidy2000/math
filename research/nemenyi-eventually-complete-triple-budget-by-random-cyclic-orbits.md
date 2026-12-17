# The sharp binary triple-loop budget at every distance for all sufficiently large orders

Keep all pair loops on n named holes and add distinct triple loops. If n≥10^9, the exact minimum number needed for target distance 1≤d≤C(n,2) is
```
max(d, ceil(n max(0,d−n+1)/3)).
```
This closes the unaddressed middle range between the [sparse Latin construction](https://github.com/eliottcassidy2000/math/blob/e669ad2ec77ba1cf1a8123eea15b0931b777ed36/research/nemenyi-latin-triple-quadratic-budget-all-multiples-of-three.md) and the [dense deletion construction](https://github.com/eliottcassidy2000/abstract-structures/blob/8b910fa1a1b8085e0fef6f08f7f8f0418ebcb2f8/abstract-concepts/nemenyi-dense-optimal-triple-banks-all-orders.md), and extends across all residue classes of n. The cutoff is deliberately generous, not claimed sharp. The result is for binary period readouts, not for smooth pressure data or scale holonomy.

## Degree-regular random packets

The all-one difference requires at least d triples and each singleton imposes degree ≥r=d−n+1. Those are the two lower bounds. The [first two bands](https://github.com/eliottcassidy2000/math/blob/bbd1f740f3e7ae1df01318afaa00055343e28a32/research/nemenyi-pair-obstruction-free-entire-second-band.md) already achieve them when d≤3(n−3), so suppose r≥2n−7. Put M=ceil(nr/3)≥d and q=floor(r/3)≥r/4. We will first choose q whole cyclic orbits of triples on Z/n, each of size n. They exist: every triple has full orbit except the cosets of the order-three subgroup if 3 divides n, which together form one orbit of size n/3. The latter contributes degree one. In particular the complete bank has degree R=C(n−1,2), and the number of full cyclic orbits is floor(R/3)≥q.

Select q distinct full orbits uniformly, giving every vertex initial degree 3q. Let W(S) count their odd reports on a support S of size 1≤k≤n/2, and W'(S) count their odd reports on the complementary support. In the full orbits an odd count per orbit is at most 3k for S (count incidences), and at most n on the complement. Across *all* full orbits the respective counts are at least
```
k [C(n−k,2)−1] ≥ k n²/20,
C(n−k,3)−n/3 ≥ n³/120.
```
For the first, count triples meeting S in one coordinate and discard at most k short-orbit triples (they are disjoint). For the second, count triples wholly in the complement and discard the entire short orbit. The displayed elementary bounds hold at the stated n; e.g. C(n−k,3)≥n³/108 for n≥12, and n/3≤n³/1080 for n≥19. There are at most n²/6 full orbits, so E W(S)≥3qk/10≥3rk/40 and E W'(S)≥qn/20≥rn/80.

For sampling q numbers in [0,1] without replacement, their sum X of mean μ obeys P(X<(1−δ)μ)≤exp(−δ²μ/2). Indeed the exponential moment is the normalized elementary symmetric mean of e^(−t x_i). It is bounded by the qth power of the arithmetic mean by pair smoothing (at fixed sum only the product term can improve), and e^(−t x)≤1−x+x e^(−t) then gives the usual exponential bound. Apply this to W(S)/(3k) and W'(S)/n. Each half-mean failure has probability at most exp(−r/640), since the normalized means are ≥r/40 and ≥r/80 respectively.

Now pad the bank by M−nq triples arbitrarily. The degrees are all at least 3q≥r−2. To bring each degree to ≥r, whenever h_v<r choose a vertex of degree >r (total degree ≥nr); the simple exchange replacing that vertex by v in some chosen triple is possible since the two degrees differ by at least two. There are at most 2n such exchanges by total deficit. Any particular report weight can fall by at most 2n in this repair. This is why *whole* random orbits matter: independently sampling triples gives a larger deficit to repair.

## Cover all supports in two ranges

The all-one support has weight M. Singletons have at least r triple reports after repair. For k=2, their weight in pairs plus triples meets d: their two degrees are ≥r and their pair codegree is at most n−2, so their total report weight is ≥2(n−2)+2r−2(n−2)=2r≥n−1+r. All complementary supports of interest are handled below.

* If r≥1024n, union-bound the half-mean events over at most 2·2^n possibilities. The total failure probability is <1. In the chosen bank, W'(S)−2n≥rn/160−2n≥r for every small support. For k≤1024, the deterministic incidence estimate for the kept bank is
  ```
  k(n−k)+W_final(S)−(n−1+r)
    ≥ (k−1)[r−(k−1)(n−1)] ≥0.
  ```
  This follows by subtracting at most n−2 per pair codegree twice. For k>1024, the simultaneous half-mean estimate instead gives W_final(S)≥3rk/80−2n≥r.

* If 2n−7≤r<1024n, only k≤2050 need repair: k≥2051 and k≤n/2 give at least 2051n/2 pair reports, more than d, for either lift. In this bounded-size range, C(n−k,2)−1≥0.49 n², so E W(S)≥0.97rk using q≥r/3−1. The 20% lower-tail bound on W(S)/(3k) shows P(W(S)<0.75 rk)≤exp(−r/640). Use the same half-mean bound as before on W'(S). The union bound is at most 2 n^2051 exp(−(2n−7)/640)<1 for n≥10^9 (its log is decreasing there). After repair, W_final(S)≥0.75rk−2n≥r for every k≥3, and W'_final(S)≥rn/160−2n≥r. The singleton and pair checks cover the remaining supports.

This gives the lower-bound number of triples in both ranges and proves the formula. The random selection is a proof of existence; it does not give a deterministic efficient algorithm to certify the final distance at these sizes.

## Structural transfers

The [dense-end argument](https://github.com/eliottcassidy2000/abstract-structures/blob/8b910fa1a1b8085e0fef6f08f7f8f0418ebcb2f8/abstract-concepts/nemenyi-dense-optimal-triple-banks-all-orders.md) supplies the degree-balancing repair; the [three-shore translations](https://github.com/eliottcassidy2000/math/blob/e669ad2ec77ba1cf1a8123eea15b0931b777ed36/research/nemenyi-latin-triple-quadratic-budget-all-multiples-of-three.md) supply full regular packets and the need to check both lifts. Applying regular packets in the entire cyclic orbit space gives concentration without a macroscopic degree cost. The [998001/decimal clock portfolio](https://github.com/eliottcassidy2000/math/blob/614eabf8ec6f32e8120ec90691473403200fb86b/05-knowledge/results/decimal_clock_proof_portfolio_20261209.md) gives a separate precedent for isolating short orbits before averaging full ones: here there is precisely one exceptional orbit and it behaves as a matching. None of these steps transfers concentration from a random model to the actual primes.
