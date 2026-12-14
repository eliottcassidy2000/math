# Near-square-root grids of Granville apices couple to independent bits

**Random growing-wheel model only.** Extend the dyadic endpoint calculation of [Kaczynski](https://github.com/eliottcassidy2000/math/commit/75d1c0d780589edfc9aef2360454bd7b4fe2f9f6) and use the eventual height cap in [Perez Ibarra–Flores Rodriguez, Theorem 1.2](https://arxiv.org/html/2612.17568v1). Fix 1/2<δ<1. For each large j put n=2^j and P=2^floor(δ j). Sample normalized apex depths
```
n+P−1, n+2P−1, ..., 2n−1 .
```
On an enlarged probability space, these apex bits can be coupled to independent fair bits (all samples, all bands) with only finitely many disagreements almost surely. In particular the sample contains n^(1−δ+o(1)) genuinely jointly controlled apex reads per band, not one per dyadic scale. This does not give a mod-four distribution for any sampled prime-index subsequence in the true prime tape.

## Endpoint ranks and a triangular read

Let h_i=(g_i−1)/2 mod 2 for the retained odd integers g_i. For any depth d≥1 the apex parity is the XOR of h_i over bit submasks i of N=d+1: the gap parity is the one-step difference of h plus a constant, and Pascal promotes that difference to order d+1. When N is a multiple of the dyadic grid spacing P, so is every submask of N. At step N all the newly needed h_i were either revealed earlier on the grid or equal h_N. Given the process through g_n, the transformation from the n/P fresh grid endpoint bits to the n/P apex parities is lower triangular with diagonal one, even though the earlier submask data need not be fair.

## Small bias at a gap of P ranks

Conditional on the revealed process through any successful grid endpoint of rank in [n,2n], concentration puts its expected rank in [n/2,4n] except on a summable event, uniformly over the grid. In the good case seek P further successes. Keep candidate sites for which the expected number of further successes differs from P by ≤sqrt(P) log n; the omitted endpoint probability is O(exp(−c log² n)) by Chernoff bounds. The cumulative counts there have variance comparable to P. Fourier inversion for the Poisson-binomial law f_i bounds its maximum atom by O(P^-1/2) and its first lattice difference by O(P^-1). Thus for endpoint weights w_i=q_i f_i(P−1), the variation over the central range inside a wheel block is O(log n /sqrt(P)), by the recursion f_(i+1)−f_i=q_i Δf_i and monotonicity of q_i there. The same estimate holds after splitting at the O(1) wheel block boundaries: the expected-rank condition, P=o(n), and F4 of the preprint keep all such sites at comparable global scale. Shifting by a sieve period Q reverses h parity; pairing the two sheets as in Kaczynski's argument costs at most Q times this variation plus endpoint atoms. All periods there have Q=n^{o(1)}. Hence the conditional bias at a good starting point is at most P^-1/2 n^{o(1)}, uniformly. This is the same pairing estimate as for doubling rank, but its variance is that of the *fresh rank gap* P.

## Use quadratic information before coupling the entire block

For a bad stop substitute an auxiliary fair bit using independent randomness; call the resulting grid-endpoint sequence modified. With the revealed history through g_n fixed, each next modified bit, conditioned on all earlier modified bits, has bias at most P^-1/2 n^{o(1)}: its conditional law is a mixture of the full-past good bounds and the fair substitutes. The binary relative entropy to fair is O(bias²). The chain rule thus bounds block relative entropy to the product fair law by
```
(n/P) P^-1 n^{o(1)} = n^(1−2δ+o(1)).
```
Pinsker gives a summable-in-j total variation bound, since δ>1/2. The probability of any bad stop in a band is also summable: all endpoint ranks lie within the deterministic expected-rank bracket except with exponentially small probability by the two bracket Chernoff tests. Consequently the actual grid endpoints and therefore the apex parity block are conditionally close to a uniform block up to a summable mean total variation error. Coupling each block to a uniform block conditional on the revealed previous bands, using independent extra randomness only after observing the current block, makes the coupled blocks mutually independent. Borel–Cantelli gives only finitely many unequal blocks. The eventual model height cap converts their parity bits to actual normalized apices.

Summing the biases rather than the information would require δ>2/3. The quadratic cost is what pushes the grid to exponent arbitrarily close to 1/2 for its spacing. The argument needs genuinely independent survivor retention, not mere endpoint parity or sieve admissibility.

## Density–precision trade for the endpoint words themselves

The same grid also couples the b_j=floor(c j) low bits of each endpoint (odd residues modulo 2^b_j) to independent uniformly odd words, whenever 0<c<δ−1/2. This combines the grid with [Euler's single-endpoint multi-bit result](https://github.com/eliottcassidy2000/abstract-structures/commit/6832135bc9e10a5c04fb2c796004bcad8b0f90c8). To see the quantitative bound, let L=2^(b_j−1), the number of odd residue classes. For a given class, the indicator minus 1/L has uniformly bounded prefix sums of size at most 2φ(Q) inside a wheel block: on each cycle of L wheel periods there are exactly φ(Q) occurrences, and a partial cycle has at most φ(Q). Summation by parts against the order-statistic weights bounds the error *per class* by P^-1/2 n^{o(1)}, uniformly in L. The conditional chi-square distance to uniform is bounded by L² P^-1 n^{o(1)}. Across the band the sum is n^(1−2δ+2c+o(1)), hence the same summable coupling. Only the least nontrivial residue bit transfers to the capped apex; the other bits are endpoint information.
