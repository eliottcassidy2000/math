# Sparse hot-gap cutoffs and the switch in indispensable primes

Start with normalized raw digits \(g=(\text{prime gap})/2-1\), so the physical offsets are partial sums of \(2(g+1)\), starting at zero. A gap is hot if \(g\ge4\). Only the finite word is assumed: at most \(K\) hot digits, all at most \(H\), and admissibility modulo the named primes.

## Sharp attained depth and an explicit sufficient wheel

| Maximum digit H | Hot quota K | First binary depth | Sufficient initial wheel ends at | Bad fully admissible words one depth earlier | One preceding bad word |
|---:|---:|---:|---:|---:|:---|
|6|2|27|17|20|`101013212012321012321651223`|
|6|3|32|17|20|`01013212232134324321523221231010`|
|6|4|36|17|2|`223215232212312232152322123101054010`|
|7|2|34|13|2|`1010132120123210132107072321223210`|
|8|2|38|23|4|`01013212232221202108701231012322212312`|
|9|2|38|23|4|`01013212232221202108701231012322212312`|

“Fully admissible” means every prime, not demonstrated prime realization. The immediately preceding words certify sharpness even with all prime tests. The exact counts include reversal separately. A bad child has a bad parent, so each finite handoff extends to all greater depths with the same hot quota and cap.

## Exact prime requirements and their nonmonotonicity

At (H,K)=(6,2) and (6,3), a set of prime tests works at the respective first binary depth **if and only if** it contains 3,5,7,11,13,17. At (H,K)=(7,2) and its first binary depth, the corresponding exact set is **3,5,7,11,13**: 17 is no longer required. More possible heights move the first guaranteed depth later; the extra room makes a smaller prime wheel sufficient. This is not a monotonicity failure at a *fixed* depth. At (8,2) and (9,2), 23 is indispensable: the same word `010132122322212021087012310123222123101` has apex 2 and fails exactly 23 at depth 38. In particular neither larger prime tests nor any subset of the wheel through 19 can replace 23 there. We do not claim the full minimal set at the last two rows.

### Sole exhaustions at (6,2), depth 27

- 3: `4400030100222303220223210200`
- 5: `2212201202164010221202102210`
- 7: `3120212013210101610153210120`
- 11: `0543210123210212310123213123`
- 13: `2212310123213123221231010543`
- 17: `0123101232102123210161253212`

The last four in that list are [Euler's witnesses](https://github.com/eliottcassidy2000/abstract-structures/commit/4d1a8de1268d72855e88b91ca3357038060c0558); the two new words close 3 and 5.

### Sole exhaustions at (6,3), depth 32

- 3: `032303212220222003030103044400200`
- 5: `021220101202104040104012322212220`
- 7: `120242204010123212202224021012321`
- 11: `022212321040401232104321021231010`
- 13: `120210123222123212343432101232105`
- 17: `161010132120123210123216512322123`

### Sole exhaustions at (7,2), depth 34

- 3: `00030302022301440003212220010120200`
- 5: `22232221220120210401022720210221220`
- 7: `01202401232101232122022105210123210`
- 11: `22321222321012021070422202122202221`
- 13: `20132131322212021070510120212232221`

## Exact verification and scope

[Standalone replay](../04-computation/gilbreath_sparse_hot_quotas_and_essential_primes_20261214.js) first checks the literal words by ordinary absolute differences and all prime residues. To prove the upper bounds, enumerate bad cones in a canonical bad-parent tree. For each eligible word keep the left and right antidiagonals, residue masks, last offset modulo each prime, and the hot count. Along an extension, the updated diagonal is the successive fold against the new digit; the penultimate entry checks left-parent ownership immediately. Use the bad left parent when present; prepend only if that parent is binary. Seed directly through width five. Prime qualification passes to subintervals because their offsets are a translate of a subset. Thus all admissible bad words occur exactly once. For the “fully admissible” column, testing primes through 47 suffices because those words have at most 39 offset slots.

This gives a necessary local density/types condition for an arbitrarily deep nonbinary cone: if all its raw digits are ≤6, at least one bad depth-36 ancestor has at least five hot gaps. If all are ≤9, some bad depth-38 ancestor has at least three hot gaps. The alternative in either statement is a larger digit. No theorem here bounds the raw gaps in genuine primes or proves anything about the prime-3 edge.

Transfer checks, not just numerical matches: the [golden inverse tower](https://github.com/eliottcassidy2000/math/commit/b71ea8d931e57f53feaed7aa0740331ab9c29f77) suggests keeping the *same marked parent* across lifts, the [chord-necklace census](https://github.com/eliottcassidy2000/math/commit/d93519e3cb85a1e33b1e1a21a609d476567283ce) suggests separating rooted and orbit counts (this table counts literal words), and [commuting isogeny grids](https://github.com/eliottcassidy2000/math/commit/39f6cf962972ad85fd5dd754dbcfec6e0d2b75da) suggest testing distinct-prime coordinates independently before inferring indispensability of any one.

## At four hot gaps, two primes become genuinely interchangeable

At \((H,K,D)=(6,4,36)\), an arbitrary set of prime tests works **if and only if** it contains \(3,5,7,11,13\) and at least one of \(17,23\). For sufficiency the table already checks the wheel with 17. Replacing 17 by 23 also yields no bad words at depth 36 (692,562 canonical visits including shallow seeds, with memory only along one path).

Necessity comes from the following exact exhaustion sets. Dropping any one of the first five cannot be repaired by any other prime. Dropping both 17 and 23 cannot be repaired either, but neither one is individually required.

- 3: `2200321020223014444030120222323200201`
- 5: `1202104040104016102212222010221232221`
- 7: `3401013212234312322125523221231012232`
- 11: `0123213123131321312321234345012321016`
- 13: `0123221231250543210123210212310101612`
- 17 and 23: `2152321232216521231012321021232101613`

Each witness has 37 digits, respects the four-hot quota, and can exhaust only primes ≤37 by its 38 offsets. This is a concrete distinction between the smallest *initial* wheel and the collection of all minimal proof wheels; it is also a case where treating each indispensable obstruction as a singleton would miss a real disjunction.
