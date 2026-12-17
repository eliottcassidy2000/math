# Optimal odd-loop repairs of the tournament pair register

Start from the [pair-loop converse code](https://github.com/eliottcassidy2000/abstract-structures/blob/f0352e2a560f7a8ceaed7883449c7832b56161de/abstract-concepts/nemenyi-pair-loop-converse-code.md) and the [four-hole tetrahedral bank](https://github.com/eliottcassidy2000/math/blob/42141cd9b49aa3da53112fe0907c97396a15b124/research/nemenyi-four-hole-tetrahedral-pressure-three-fault-charts.md). Work with the full binary period register, not real stress amplitudes on a fixed net.

**Theorem.** Keep all pair loops on (n\ge4) named holes. For (1\le d\le2n-4), the minimum number of distinct triple loops required for distance (d) is
```
M(n,d)=\max\left(d,\left\lceil n(d-n+1)_+/3\right\rceil\right).
```
More generally, restrict new loops to any fixed odd size (s\le n). Replace 3 by the smaller of (s) and (n-s) when (r=(d-n+1)_+>0); if the answer exceeds the number of available s-subsets, the target is impossible in that size. At the tetrahedron, the four triples are therefore the unique triple bank that raises distance from three to four.

**Proof.** For a difference supported on (S), the tournament pair register sees exactly |S|(n-|S|) switches. If (2\le|S|\le n-2) this is already at least (2n-4). There remain three kinds of nonzero differences. For the full set, all (m) odd loops read one. For a singleton {v}, the additional weight is its incidence degree (h_v) in the chosen odd-loop hypergraph; for its complement, the additional weight is (m-h_v). Thus to meet (d) exactly the conditions are (m\ge d) and (r\le h_v\le m-r), where (r=(d-n+1)_+). Summing the degrees gives (sm\ge nr), and summing their complements also gives ((n-s)m\ge nr). The smaller of (s) and (n-s) thus controls the general budget, with denominator zero interpreted as infeasible when (r>0). For triples on (n=4,5) the complement bound does not change the displayed (M(n,d)) because (m=d) already suffices for the entire specified range. For (n\ge6) the smaller denominator is 3. 

For sufficiency, take (m) distinct (s)-subsets and repeatedly balance the degrees. If (h_u\ge h_v+2), some subset containing (u) but not (v) has its (u\mapsto v) replacement absent: otherwise the replacement would inject the (u)-only subsets into the (v)-only ones. Swap that subset. The sum of squared degrees decreases strictly, so the final degrees are all (\lfloor sm/n\rfloor) or (\lceil sm/n\rceil). The two average bounds now imply both desired degree bounds. This is an exact finite repair by single swaps using only physical loops.

Taking (d=2n-4) gives (M=\max(2n-4,\lceil n(n-3)/3\rceil)) triples: 4, 6, 8, 10, 14, 18 for (n=4,5,6,7,8,9). At eight holes lone-vertex coverage first strictly exceeds the global-complement budget (at seven the two integer budgets tie). Exhaustive enumeration over all triple subfamilies of four, five, and six holes agrees up to the stated distance threshold. Any reference tournament works because changing it translates the pair reports, not their distances.

**One step above the threshold.** At (d=2n-3) with (n\ge6), the only newly exposed supports are pairs and their complements: |k| from 3 to (n-3) already gives (3(n-3)\ge2n-3). For a pair {u,v} the additional weight is
```
h_u+h_v-2h_{uv},
```
where (h_{uv}) counts selected loops through both. Thus the new exact condition is that no two incidence columns are identical or complementary. More generally up to distance (3(n-3)), add (d-2(n-2)\le h_u+h_v-2h_{uv}\le m-d+2(n-2)) for every pair to the singleton and global conditions. This separates an actual second-order obstruction from merely needing more one-point degree. No assumption about independence of the pair weights is made.

## Structural links from the archive

- [Four-adic six-edge atlas](https://github.com/eliottcassidy2000/math/blob/bba36130907262a16826f601f6b64a01d8f65e00/05-knowledge/results/four_adic_gluing_and_six_edges_20261209/README.md): the intermediate bit is needed to control the overlap after grouping levels in twos. Here it is the global complement, and each odd loop reads it without changing the pair chart.
- [Fixed mod-five Gilbreath mask](https://github.com/eliottcassidy2000/math/blob/67aaec3582be59c936d85a46ae16cd153feab92d/research/gilbreath-mod-five-four-mask-bits-exact-five-error-correcting-reads.md): both optimize reports under a physical read constraint, but the mod-five problem encodes in ℚ/4 and uses product-derived rows. The exact transferable step is checking which support sizes can still miss the distance target after the first register, not identifying the two report alphabets.
- [Petersen and Tate signs](https://github.com/eliottcassidy2000/math/blob/bba36130907262a16826f601f6b64a01d8f65e00/05-knowledge/results/mazur_three_five_petersen_richelot_boundary_20261209.md): both examples have an order-two ambiguity after forgetting a mark. Here odd loops split a vector-space quotient; this does not split a Tate extension or its Kummer class.
