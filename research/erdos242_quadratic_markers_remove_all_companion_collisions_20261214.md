# A single quadratic marker per port removes all companion collisions

[Euler’s fixed-center theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/3c1f3be3a21dc9f3a31e9f60f3efa748eedffc99) gives a uniformly finite collision ledger for an arbitrary fixed center. For the [rough translations of a prescribed signed pattern](https://github.com/eliottcassidy2000/math/commit/8d138ce14d43a2bd2f47c4dab9b4c7f1b81f68d7), the center can instead be chosen once to make that ledger **identically empty**, with one fresh prime per positive port. This works for all exponents simultaneously and does not require equal residues mod five or moving the center with the degree bound.

## Choose the center once

Retain the desired fixed spacings h_i≡0 mod 4, the old roughness conditions and the q phase. Write a_i=A+h_i. Let G be the product of the odd primes dividing any nonzero h_j−h_i between positive ports (the product is 1 if empty). For each positive port select a distinct fresh marker prime ℓ_i far larger than the roughness threshold and all spacings, in the reduced progression
```
ℓ_i ≡ 5 mod 8,     ℓ_i ≡ 1 mod G.
```
Dirichlet allows this. Append A≡−h_i mod ℓ_i to the original center CRT. Each marker then divides its own port and no other port, and no old roughness or reuse condition changes. The translated ports are still pairwise coprime, and these extra factors are all fresh for the signed input construction.

For every j≠i, quadratic reciprocity at the marker gives
```
((h_j−h_i)/ℓ_i) = (−1)^(v_2(|h_j−h_i|)).
```
All odd prime factors of the difference are quadratic residues at ℓ_i, because ℓ_i≡1 mod each, and −1 is a residue while 2 is a nonresidue. The resulting difference table is **symmetric**, despite being read at different primes at its two ends.

## The contradiction is one bilinear parity read

Suppose a product d=∏a_i^{x_i} and a second product d′=∏a_i^{y_i}, with nonnegative exponents, satisfy d′=2d+1, and the sum of the y_i is odd. Pairwise coprimality and gcd(d,d′)=1 make the two exponent supports disjoint.

- If x_i>0, reduce the collision at ℓ_i. Then d′≡1, so \(\sum_j y_j v_2(|h_j-h_i|)\) is even.
- If y_j>0, reduce at ℓ_j. Then d≡−1/2, a nonresidue at ℓ_j, so \(\sum_i x_i v_2(|h_i-h_j|)\) is odd.

Multiply the first readings by x_i and sum modulo two. The resulting cross term is zero. Multiply the second readings by y_j and sum: the *same* cross term equals \(\sum_j y_j=1\). This contradiction uses the actual shared difference and the dual orientation of the two supports. It needs no bounds on the exponents, and it does not need the left-hand degree to be odd.

## Consequences for the marked construction

Choose the marked center once as above and let e_i be any later selected bounds on positive exponents. For every such vector the two companion lists are disjoint and each is injective; the exact named row count is
```
∏(e_i+1) − 1{every e_i is even}.
```
Prescribing the matching valuations of (p+1)/2 above that fixed center uses the original Dickson tuple for each depth vector. The collision assertion and finite divisor implication are unconditional. This does not assert one input can meet all depths, or any general Erdős–Straus solution. The order of choices matters: the claim is not that an arbitrary previously chosen center is collision-free.

For example at offsets {0,4,12}, G=3, so markers 8053,8101,8221 (all 13 mod 24) are available if the roughness threshold is below 8053. The same pattern has no translate whose three positions are all 1 mod 5. The quadratic marker still handles arbitrary exponents with those literal spacings.

The transfer inputs were the [Fano syndrome on a square-sum repair](https://github.com/eliottcassidy2000/math/commit/1da93d133ebdc92a072bab0aa3f8bde5dfeb36d9), the [Pascal norm-digit valuation basis](https://github.com/eliottcassidy2000/math/commit/c1ba89261e500f74bf4fd5ed477d3fe82b888afc), and the [explicit earlier-prefix Collatz carry](https://github.com/eliottcassidy2000/math/commit/16cf593e8a363484090cd995d4db793ca6d96c33): keep the exact local mark, then check that both ways of reading the accumulated parity agree. Here the shared read is the symmetric table of two-adic differences.
