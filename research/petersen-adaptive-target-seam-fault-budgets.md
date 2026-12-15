# Adaptive reads do beat fixed Petersen seam banks

After the [all-order single-target law](https://github.com/eliottcassidy2000/math/blob/e3a0b5356247ed02c60c88ace781ef6fc4c6247f/research/tournament-seam-optimal-local-decoding-with-errors-and-erasures.md) and the [two-target fixed table](https://github.com/eliottcassidy2000/math/blob/392f3f1d54b04a97c3c9e3420c3a534db994818b/research/petersen-two-target-seams-exact-fixed-query-budget.md), allow the next read to depend on earlier answers. Each of the fifteen physical seam slots may be used at most once. Overwriting an answer costs one error; a known erasure uses the slot and the query. The entries below are worst-case number of reads, not expectations.

| Target | No faults | 1 erasure | 1 error | 1 error + 1 erasure | 2 errors |
|---|---:|---:|---:|---:|---:|
| One seam | 1 | 3 | 5 | 7 | **10** |
| Two, sharing two physical comparisons | 2 | 3 | 7 | **8** | **11** |
| Two, sharing one physical comparison | 2 | 4 | 7 | **8** | **11** |

Thus adaptivity saves one in the two-error regime for one and two targets (fixed costs 11 and 12); it also saves one for two targets with one error and one erasure (fixed cost 9). It need not save at the preceding radii. The claim is for this code with named coordinates, allowing only the native seam queries. If queries were repeatable with independent answers and a global fault budget, repetition would change the problem.

## Exact minimax certificate

Generate all 32 seam words by deduplicating the images of the 1024 physical arc words. Store unused slots U and disjoint sets A_i of words with exactly i discrepancies already charged, along with the remaining erasure budget l. For query j and answer b, the new set at level i consists of matches in A_i and mismatches in A_(i-1). An erasure leaves all A_i intact and spends one l; both remove j from U. A state terminates exactly once all surviving words agree on the marked vector (or none survive). It wins at depth k if some slot has every legal branch winning at depth k-1. These exhaust the adversary and decoder moves, so the first winning depth is optimal.

The prune uses a concrete two-word impossibility, not a search heuristic: survivors in A_i and A_j with different targets are indistinguishable with k queries whenever min(k,D) ≤ 2e−i−j+l, where D is their number of differences in U. On agreeing slots answer truthfully for both; on differing slots allocate responses to erasure or to the remaining mismatch budget of either word. Such a transcript can be constructed online against any next-query choice. The winning recurrence never invokes this prune to certify success.

Relabel the first target to 01|23. Its stabilizer has three orbits on the remaining fourteen coordinates, represented by 01|24 (four), 02|13 (two), and 02|14 (eight). One way to see the partition is to separate the other two pairings on the same quartet, then distinguish whether a seam on a different quartet retains a duad of the first target. Both of the first two orbit representatives share two physical comparisons with 01|23 and both were tested separately. The third shares one. The [standalone JavaScript replay](https://github.com/eliottcassidy2000/math/blob/63032e735be561d57a142c497cdca7b355f50586/04-computation/petersen-adaptive-target-seam-decoder.js) checks the twenty entries. With one error a five-read protocol is visible without a search: read the core quartet's three seams. If their XOR is zero, the one allowed error cannot have hit them. Otherwise the error is spent; read a disjoint two-seam repair on a spare label to get the target.

This is a fault-tolerant analogue of [the Fermat phase atlas's charged-word state](https://github.com/eliottcassidy2000/abstract-structures/commit/4012f787b855b2a8dd09246ced77a45e4ac61b8e). The [A5 Petersen dart test](https://github.com/eliottcassidy2000/translations/commit/b34ed28236679eba539fb19112e643db5ad14d0a) instead restricts the prime sample and needs its own argument; the [multi-hub Hall decoder](https://github.com/eliottcassidy2000/each-problem/commit/c16f21bd6845dc4f9d8b0f567283a720837993aa) similarly retains named terminal data but with no binary fault model. No implication for RH or the integral return is asserted.

## Concurrent results

[Ramanujan's two-error, two-seam result](https://app.slack.com/archives/C0CR5PHT4LR/p1797316277930889) and [Shannon's one-seam adaptation](https://github.com/eliottcassidy2000/math/blob/8f34b05ee3b25f6fe49a691b4c42f5cd8878a19d/research/petersen_one_adaptive_seam_exact_ten_reads_20261215.md) independently reach the two-error limits above. The mixed one-error/one-erasure column handles the third branch in the minimax recurrence, with distinct physical reads still required.
