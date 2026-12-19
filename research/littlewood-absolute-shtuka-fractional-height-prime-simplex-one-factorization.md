# Exact fractional-height valuation simplex from a complete-graph one-factorization

The [four-coordinate incompatible-layer example](./absolute-shtuka-source-fractional-height-common-layer-test.md) extends to arbitrarily many *selected* primes on one physical marked board. It gives the whole feasible region, not just incompatible extrema. This is an ordinary integral layer model, not a failure of the original arithmetic height axiom.

## Board and exact feasible region

Use 2m coordinates, m≥2, and two added columns `u=(1,…,1)^T` and `v=(x_1,…,x_(2m))^T`. On a layer keep all coordinate axes except two; then adjoin u and v in that order. For missing pair ij, its basis determinant is ±(x_j−x_i). Distinct x_i ensure both added columns increase rank in every layer, so their reported masses are 1.

Partition the edges of K_(2m) into 2m−1 perfect matchings. Explicitly label the vertices ∞ and Z/(2m−1): round r pairs ∞ with r and pairs r−t with r+t for 1≤t≤m−1. Each finite pair belongs to exactly the round of its midpoint, and the infinite pairs each occur once.

Choose k≤2m−1 of those rounds, distinct primes p_1,…,p_k all ≥m, and arbitrary positive integer depths e_1,…,e_k. For each q assign the m pairs in its round distinct residues r∈{0,…,m−1} mod p_q. On the two ends of its pair set x equal to r and r+p_q^e_q modulo p_q^(e_q+1), respectively. CRT at the coordinate registers gives one integer column v. For the selected primes the exact valuation marks are
```
v_(p_q)(x_i−x_j) = e_q  if ij belongs to round q,
                   0    otherwise.
```
There is no claim about primes outside the selected bank.

Prescribe coordinate-axis masses sh_i=1−1/m, and write z_q for the expected valuation at p_q divided by e_q. A common layer law has probability mass 1 on missing pairs, with every vertex having probability 1/m of being missing. As the chosen rounds are disjoint, necessarily z_q≥0 and Σz_q≤1. If all 2m−1 rounds are chosen, equality is compulsory. Conversely, for a given z, put probability z_q on drawing a uniformly random edge of round q. If a round is unselected, put the leftover probability on a uniformly random edge of that round. Every such draw gives every vertex marginal 1/m. The reported axis and added-column masses are therefore exactly fixed, and the common-layer valuation region is the entire simplex (the equality face for a full bank). For m=2 this recovers the three-round structure behind the two-prime example.

## Selected-prime height cost

The primewise independently optimized sum is Σ_q e_q log p_q, whereas the best common law pays only max_q e_q log p_q on this selected bank. This is an arbitrarily large multiplicative gap: for any k choose m with k≤2m−1; for large T take e_q=floor(T/log p_q), so the ratio tends to k. The gap is not a claim about the full archimedean determinant, since other primes may contribute. Nor does equality of column masses determine the matching law: the hidden round is the information that the report discarded. This is the round-robin counterpart of the repo's [marked determinant entropy transport](./absolute-shtuka-source-height-transport-determinant-entropy.md).

The construction is fully explicit without a search: e.g. m=3 gives five rounds on six coordinates, and one may use primes 3,5,7,11,13 with any five depths. The composite CRT modulus is just a convenient existence certificate for a fixed integer column.
