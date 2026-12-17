# The first Witt rung measures the cubic moment of actual prime gaps

Let Eν be the exact discrete rounding loss at depth three and total degree 2ν+1: the minimum of the auxiliary ratio over primes minus its real minimum over bases p≥2. Let P tend to infinity through primes and write g_p=p_next−p. Then
```
  sum_(ν≥5, 4ν+2≤P) ν^5 Eν  ~  (5/32768) sum_(p_next≤P) g_p^3.
```
In particular, the left side is at least (5/32768−o(1)) P(log P)². The gap endpoints in this statement are genuine consecutive primes. No conjectural prime independence, uniform gap upper bound, or run bound is used.

## Proof

The [pointwise discretization formula](https://github.com/eliottcassidy2000/math/blob/8f2706026ff8244414d91984587e5014efdb74c7/research/cramer-gap-equivalent-depth-three-witt-discretization.md) gives
```
 ν^5 Eν = (15/2048 + o(1)) dist(xν, primes)^2,
 xν = 4ν+2 + O(1/ν).
```
The exact first-rung bracket or the finer center asymptotic in the source program gives the second line. Write Sν=4ν+2. Since distance to a set is 1-Lipschitz, replacing xν by Sν changes the squared distance in a gap of length g by O(g+1) per sample (the bounded displacement would already suffice). For a full gap p≤Sν≤q of length g, the distance at the sample is min(Sν−p,q−Sν). The function min(x,g−x)² on [0,g] has total variation g²/2 and integral g³/12. Hence its sum on any step-four progression is g³/48+O(g²), uniformly in the alignment of that progression with the gap. For example, bound the discrepancy in each length-four cell by four times the variation on that cell, with O(g²) for the at most two boundary partial cells. With P prime the displayed sum uses full gaps only, up to a bounded initial contribution. Different gaps do not double-count any sample past 2, since Sν is even.

For the error, Cauchy–Schwarz gives
```
  sum g_p² ≤ (sum g_p³)^(1/2) (sum g_p)^(1/2).
```
Also by Jensen, sum g_p³ ≥ (P−2)³/(π(P)−1)². The [prime number theorem](https://dlmf.nist.gov/27.2.E10) then shows sum g_p² = o(sum g_p³), with at least a logarithmic saving. The uniform pointwise o(1) along ν is absorbed by discarding finitely many small ν and bounding all later relative errors by a fixed ε, then sending ε to zero. Multiplying 15/2048 by 1/48 gives 5/32768. The Jensen estimate gives the lower bound.

The same Riemann-sum argument works for every fixed positive integer k: summing (ν^5 Eν)^k gives asymptotically
```
  (15/2048)^k / [4 · 2^(2k) · (2k+1)] · sum_(p_next≤P) g_p^(2k+1).
```
The error is O(sum g_p^(2k)), which is negligible by log-convexity of moments and the diverging mean gap. Thus a bound on these count losses would constrain averaged prime gaps; knowing the real optimizer or knowing the two candidate formula does not by itself give such a bound.

Archive parallels: [exact skew vs averaged pricing in the adjacent-sum fiber](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adjacent-sum-fiber-convex-pricing.md) separates the rounding cost from the underlying carrier; [cold-word affine sieve weights](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cold-prime-gap-word-affine-sieve-weights.md) distinguish an exact local weight from an actual sequence census; [convex pinwheel seams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/convex-pinwheel-seams-and-factor-pairs.md) separate a real optimizer from its arithmetic realization. This comparison says nothing about Gilbreath's parity or odd-modulus runs.
