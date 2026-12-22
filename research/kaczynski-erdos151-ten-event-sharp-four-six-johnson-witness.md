# Ten-event triangle-free star sharp bound and unique extremal bank

2026-12-22. The new [ten-event 12–14 bracket](https://github.com/eliottcassidy2000/math/commit/0a01c37ce151e0c2377936d42775872766764b35) closes at **14**, with one structural extremizer.

Take K_(4,6), with the six columns indexed by all two-subsets of its four row vertices. Orient entry from the row to the column iff its row lies in the named two-subset. For any permutation of the four row vertices, the six binary columns run over exactly 1100,1010,1001,0110,0101,0011. Their optimal insertion costs are 0,1,1,1,2,2; sum 7. Columns are independent, so every optimal ordering has cost 7. The [star formula](https://github.com/eliottcassidy2000/math/commit/2acea9bffc2ed2f0ad8323703374249dc9e2a495) realizes all ten spokes switching in one sector and the peripheral edges unchanged. Hence excess 14. Upper bound 14 for all triangle-free bases is already proved in the bracket.

## Classification of equality

Any extremal precedence graph D has at least 22 edges by the insertion bound. It must be bipartite: if not, choose a shortest odd cycle of length l=5,7,9. It is induced. Each external vertex has at most two neighbors on the cycle. Indeed, three or more neighbors give cyclic gaps at least two by triangle-freeness, at least one odd since l odd; the odd gap is <=l-4 and, with the two extra spokes, gives a shorter odd cycle. The off-cycle graph has at most floor((10-l)^2/4) edges by Mantel. Thus E<=l+2(10-l)+floor((10-l)^2/4), giving at most 21,15,11 respectively. Contradiction.

A bipartition with both shores nonempty and <=10 sites has capacity at least 22 only when the smaller shore has size 4 or 5. If size 5, the graph is a subgraph of K5,5, so Euler's exact full-board census bounds FAS by 6 using arbitrary orientations for missing edges. If size 4, insert the other six sites independently into a uniform order of the four rows. Since rho_d<=rho_4=7/24 for all d<=4, FAS <= (7/24)E. The only integer E with FAS=7 is E=24. Then every site belongs to K4,6; every column has equal unit weights and must attain the best four-row expected cost, possible only for balanced masks. The [Johnson saturation theorem](https://github.com/eliottcassidy2000/math/commit/a93c430134b36f42b21a1c5112a55b0635ab40ba) forces constant aggregate column weight on the six two-subsets. With six columns all must occur once. Thus the extremal precedence graph is unique up to isomorphism, including global converse (complement the column labels). Two nonempty sign sectors cannot be extremal, since K4,6 is connected.

The degree-nine witness is exactly this bank with one column removed; the jump is a literal closing of the full six-edge K4 orbit, not a new 5×5 rectangular effect.

## Three archive transfers
- [A000568 sixth-bit signed coprime K4](https://github.com/eliottcassidy2000/math/blob/main/research/riemann-a000568-sixth-bit-signed-k4-and-first-three-loop.md): the three complementary matchings of the six subsets are a shared register for the four-row permutation cost; its full orbit matters, whereas in the Burnside congruence the integer K4 count is read modulo four.
- [Robust binary blocking banks five-circuit threshold](https://github.com/eliottcassidy2000/math/blob/main/research/binary-robust-blocking-banks-five-circuit-threshold.md): the shortest-odd-cycle neighbor bound transfers verbatim from a Cayley sum-free condition to a dense arbitrary orientation base.
- [Two Frobenius primes for an entire Johnson grid](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/kaczynski_johnson_galois_pair_grid_exact_prime_bank_size_20261212.md): the exceptional (n,k)=(4,2) grid needs two conjugacy classes for pair distances; here equality needs all six actual subsets, a different resource on the same marked Johnson space.

This solves the ten-event local tariff and its extremal shape, not unrestricted Erdős 151.
