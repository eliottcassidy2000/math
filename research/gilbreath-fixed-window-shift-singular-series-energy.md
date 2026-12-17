# Cross-window singular series has an additive-energy variance law

The [two-billion actual-prime scan](https://github.com/eliottcassidy2000/math/blob/8bc8d6c8c9ad4df1463dd7ca8e3461d0276add69/research/weil-gilbreath-five-six-bit-uncapped-through-two-billion.md) gives two concrete pairs of window shapes. Keep each shape fixed and vary their relative displacement, rather than keeping a bridge fixed and toggling its ports. The resulting local-density ratio has **mean one across half-gap displacements**, but its second moment detects the additive energy of the two shapes. This describes shifts of fixed finite constellations, not the frequency or minimum span of actual prime pairs.

## Local factor and the correlation of two shifts

In half-gap coordinates, take finite integer sets A,B, each admissible at every odd prime. At an odd prime p let a,b be their numbers of distinct residues, and let I(h)=|A mod p ∩ ((B+h) mod p)|. Define
```
C_p(h) = p(p−a−b+I(h))/((p−a)(p−b)).
```
This divides the avoidance weight of the union by the two individual weights. Prime 2 is deliberately removed: in physical coordinates both windows are doubled and its joint-to-individual ratio is always 2. For uniform h mod p, sum_h I(h)=ab by counting residue pairs. Thus E[C_p]=1. For any shift j put E_p(j)=sum_h I(h)I(h+j). Then
```
E[C_p(h)C_p(h+j)] =
   1 + [p E_p(j) − a²b²]/[(p−a)²(p−b)²].
```
At j=0, E_p(0) counts ordered pairs of representations of the same difference. In particular the primewise variance need not be controlled by support sizes alone. Different primes compose by CRT, giving exact products for both displayed moments on every finite wheel.

## Passage from finite wheels to all odd primes and integer shifts

For fixed A,B let D={a−b:a∈A,b∈B} as a set of integers; omit the finitely many shifts in D where sites coincide over the integers. For all sufficiently large primes p, the factor is positive, with log C_p(h)=O(p^(−2)) unless p divides some nonzero h−d, d∈D; in that case log C_p(h)=O(1/p). Constants may depend on A,B. Thus the full product C(h) exists. For uniform h in [1,H], the mean of the large-prime absolute log tail after P is bounded by
```
O(sum_(p>P) 1/p² + H^(−1) sum_(p≤H+max|D|) 1/p).
```
This counts at most H/p+1 shifts in each specified congruence class. It tends uniformly in the limiting average to zero as P grows.

For uniform integrability, all partial products and the full product are dominated by a constant times
`M(h)=prod_(d∈D) prod_(p|h−d) (1+K/p)`
with fixed K. Every fixed positive moment of M is bounded in the H-average. By Hölder this reduces to a single d and exponent, replacing the local factor by at most 1+K'/p. Expand over square-free divisors j of |h−d|. The average is bounded by a constant times the convergent series sum_j μ²(j)(K')^ω(j)/j²: only j≤H+max|D| can occur, and H/j+1=O(H/j) for these j. Now the truncated and full factors agree at every zero from a small prime, and elsewhere convergence in probability follows from the log-tail estimate. Hölder with the uniform moment bounds allows passage in the mean and in the pair moment (also for h+j). Therefore as H→∞ the means of C(h) and C(h)C(h+j) are the corresponding CRT products. For the latter the large-prime factors have the form 1+O(p^(−3)), since E_p(j) is bounded by |A|²|B|² for fixed shapes. This controls the density observable, not the occurrence of the prime tuples.

## Two actual shapes as checks

For five bits the scan's half-offset sets are A={0,1,15,31,66,70} and B={0,1,15,63,66,70}. For six bits they are A={0,1,15,21,103,106} and B={0,1,15,85,103,106}. Every admissible shift in both cases is 0 mod 3. The five-bit shapes exclude no other shift classes at odd primes. The six-bit shapes additionally exclude two classes mod 5; no larger prime excludes any shifts. So the exact fractions of shifts with positive product are 1/3 and 1/5. The finite-wheel second moments through 1999 are, respectively, about 4.07965 and 7.59419; the second pair is substantially more phase-sensitive even after mean normalization. At p=5 alone, the factors for the second moments are 1+4/36 and 1+14/16.

For the [span-versus-placement dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/94bc65d4bfab5097e059eab947d82d70b793e57d/abstract-concepts/wheel-phase-clipping-and-bridge-facets.md), this adds a different observer: the scalar span doesn't record the collisions, while the energy exactly counts repeat collisions under a moving shift.
