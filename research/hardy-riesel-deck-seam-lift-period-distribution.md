# Exact period counts in every composite-clock seam fiber

[Euclid’s least-period theorem](https://github.com/eliottcassidy2000/math/blob/93745683b951da6086bdd3df7048a76d54fe531d/research/euclid-riesel-deck-seam-minimal-lift-period.md) determines the shortest possible period of a lift. The complementary question is how many lifts have each period. The answer remembers the whole named deck action even when the shortest lift needs only a small part of it.

Use the full deck-character gluing group D for a free odd d-clock over a genus-two base, with the map to the base–Prym seam (Z/d)². Let s be a seam element, let `n=ord(s)`, and write `k₀=n/rad(n)`. For each prime p^a exactly dividing d, put m=d/p^a, b=v_p(k), and
```
J_p(k)= Σ_{i=0}^{a−1} p^min(i,b).
```
The number of lifts of s whose period **divides** k is
```
0,                                                   if k₀ does not divide k;
∏_(p^a||d) p^[2 gcd(m,k) J_p(k)−2 min(a,b+1)],        if k₀ divides k.
```
Thus the distribution in a seam fiber only depends on the shortest allowed period, not on the order of the seam element itself. Möbius inversion over k|d gives the number with period exactly k; dividing that count by k gives the number of deck orbits. These are exact counts for a finite gluing quotient, not period claims about a graph embedding or about Riesel numbers.

## The missing prime-to-p factor

Start with the [full deck CRT splitting](https://github.com/eliottcassidy2000/math/blob/2cfca18a8d81ba8527e656079bd8eac898ca21bf/research/riesel-odd-prym-composite-clock-crt-integral-smith-law.md). Each p-primary part of D has two copies of D_a ⊗ Z_p[C_m] in homogeneous cyclic generator coordinates. In each tensor product the named rotation is the product of its p-power and prime-to-p rotations. The two actions commute and have coprime orders, so a vector fixed by their product at stride k is fixed by both factors separately: taking powers isolates each factor. In the regular m-coordinate the survivors are precisely the vectors constant on its gcd(m,k) cycles. This holds with coefficients in D_a; no diagonalization or choice of an algebraic closure is needed. In each such cycle the coefficient belongs to the local t^k-fixed subgroup, whose order is p^J_p(k) by Euclid's orbit-sum recursion. Thus the total number of t^k-fixed classes is the product of p^[2 gcd(m,k)J_p(k)].

To impose the seam value, use the same augmentation image as Euclid. On the p-primary seam it has size p^[2 min(a,b+1)], and all attained targets have equally many fixed lifts as cosets of the kernel. The prime-to-p invariant constant block contributes no obstruction to that image: the all-ones vector on the m positions is fixed and has augmentation m, a unit at p. This gives the quotient of sizes in the formula.

## The 45-clock: short possible, long typical

For d=45 the 225 seam values with a fixed lift have **nine fixed lifts each**. The other 1,800 seam values have **50,625** minimal-period lifts each (all of period three). Yet a uniformly chosen lift of **any** seam value has full period 45 with probability exactly
```
(1−3^−32)(1−5^−12).
```
Indeed the full fiber size is 3^36·5^16. The only maximal proper divisors of 45 are 9 and 15; their fixed-lift counts are respectively 3^4·5^16 and 3^36·5^4 in every fiber, with intersection the period-dividing-three lifts, 3^4·5^4. Inclusion–exclusion gives the displayed probability. The shortest-lift period and the typical-lift period answer different questions even on the same seam data.

The orbit count can be reproduced by substituting k∈{1,3,5,9,15,45} into the formula and subtracting all proper-divisor counts. There are 9 vs 0 lifts of exact period 1 in the two fiber types, 50,616 vs 50,625 of exact period 3, and 387,420,480 vs 0 of exact period 5; the two fiber types have identical counts at periods 9 and 45. No arithmetic covering or cryptographic interpretation is involved.

## Full-period abundance is independent of the seam value on every mixed clock

The underlying fixed-count calculation was also obtained independently by [Cauchy](https://github.com/eliottcassidy2000/math/blob/f77ec3d6bdd1a237da70628274bce27f86ffb4d9/research/cauchy-riesel-deck-seam-all-lift-period-counts.md). Its inclusion–exclusion has a uniform consequence. If d has at least two distinct prime factors, the number of lifts of exact period d is the **same in every seam fiber**. Indeed the only terms in the divisor inversion for exact period d have k=d/e with e squarefree. Such k are all divisible by d/rad(d), so all seam values are admissible in every term and have the same fixed count. This remains true even when their minimum lift periods differ substantially.

There are always such full-period lifts. For a prime ℓ|d, in the probability of being fixed at stride d/ℓ choose any p≠ℓ dividing d and write d=p^a m. Its p-part alone gives the saving factor
```
p^(−2m(1−1/ℓ)(1+p+⋯+p^(a−1))).
```
This follows by comparing gcd(m,d/ℓ)=m/ℓ to m; the admissible seam quotients in both strides are the same. In particular this factor is at most 3^(−2(ℓ−1)) for odd clocks, since m≥ℓ. Summing over all primes ℓ|d is bounded by Σ_{ℓ≥3}3^(−2(ℓ−1))<1. Thus the top period occurs in every mixed-clock seam fiber, with a fiber-independent probability. At a prime-power clock d=p^a, by contrast, the actual deck order on D is p^(a−1); the proper strides in the inversion for that period do not necessarily admit every seam value.
