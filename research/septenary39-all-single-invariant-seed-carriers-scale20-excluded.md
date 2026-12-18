# Scale-20 invariant seed supports also exclude width 39

The [single-seed exclusion through scale 16](https://github.com/eliottcassidy2000/math/blob/a2d263a988b84756d4001728d172d7e77b3fe30b/research/septenary39-all-single-invariant-seed-carriers-through-sixteen-excluded.md) extends to the next positive fully invariant scale, 20. Among **17,893** invariant multisets, there are **16,929** distinct supports. 7,030 direct named-cell exact-cover tests exhausted in 1,061,722 nodes; a further 9,899 supports were ruled out because they lie inside a rejected support. None hit the 60,000-node cap per test. Combining with the earlier exclusion, no single fully invariant seed at scale at most 20 contains an asymmetric width-39 bank.

The candidate 39 rows are not required to be invariant. Distinctness is forced at scale one because the published unit-demand-cell check applies to every permutation. In particular this includes both [350-permutation supports](https://github.com/eliottcassidy2000/math/blob/e9ceec3e76455d11c23a6b42d7cacaf08b1277a6/research/septenary39-target-specific-cofinite-carriers-350.md), but goes beyond those two individual tests. Unions of several seeds at scales greater than the tested budget, and arbitrary supports, are not excluded.

## Replay

Run the compiler and replay from the scale-16 note with the following two exact substitutions:

1. Replace `for(const d of [8,12,16])` by `for(const d of [20])`.
2. Replace the expected final tuple by `[[20,17893,16929,1061722,7030,9899,0,null]]`.

The support-containment step passes down an already proved exclusion. It never adds a constraint on the selected width-39 rows.
