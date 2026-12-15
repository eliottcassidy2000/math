# Exact adaptive erasure price of a named rank-three phase

[Lagrange's fixed bank](https://github.com/eliottcassidy2000/math/blob/90da392af6cd83392b9976e715a9c99f0e4942c2/research/project11_coprime_grid_exact_named_phase_fault_price.md) gives sharp prices on axis-only coprime Frobenius grids. For adaptive **known erasures**, no axis-only hypothesis is needed.

Let S contain the target z and the distinct available projective read labels of a supplied rank-three configuration. Each label represents a fixed linear functional up to a known scale. Put M equal to the largest number of available labels on a line through z. Let E=|S|−1−A, where A is the largest number on a line missing z. For e>E erasures no strategy succeeds, and for 0≤e≤E the exact unit-price worst-case adaptive read count is

```
e=0:           1
1≤e≤M−2:      e+2
e≥M−1:        e+3
```

## Proof

A named value is determined precisely when the successful rows span its row. Otherwise a vector in their common kernel changes the target, so even an algorithm using the returned values cannot distinguish two inputs on the all-zero successful transcript. Erasing the complement of a maximally occupied target-free line makes recovery impossible. Conversely any proper subspace missing the target extends to a line missing it, and a successful collection obtained from all reads cannot lie on such a line after at most E erasures.

For low load, query e+2 sites along a longest target line and use any two successes. For high load, whenever the successes do not yet span the target, query a new label outside their span. One is always available: otherwise everything but the already erased labels would be confined to a target-free line. Every success increases rank, so there can be at most three successes before recovery, for at most e+3 queries. Choices need only use the erasure labels, not returned values.

Against e+1 reads with e>0, erase the first e−1 reads. In the last two slots allow at most one success, never at z: if the first is z erase it, otherwise allow it and erase the second. The strategy may stop earlier but does not recover the target. Against e+2 reads at e≥M−1, erase z if it is queried first, and allow the first non-target read P to succeed. Erase all queries still on Pz until the first label Q off Pz; this spends at most M−1 erasures. Allow Q to succeed and erase any later reads. If Q appears, there are just two successes and their span misses z; exactly two successes make the total number of erasures at most e. If Q never appears, the line cap still makes this branch affordable. This proves the adaptive lower bound.

## Grids and Singer

On an axis-only A₀-by-B₀ rectangle (A₀≤B₀), M=B₀ and E=A₀B₀−B₀−1. In the [3-by-4 case](https://github.com/eliottcassidy2000/math/blob/2689a83306b8571e1bc69fb45874bce01a980039/research/project11_coprime_frobenius_grid_exact_erasure_and_affine_ratio_test.md), seven erasures cost **ten adaptive versus twelve fixed**. At maximum load and A₀≥3, the exact saving is B₀−2: if a fixed bank omits k labels, every non-target long row must lose at least k labels to lower its load cap from B₀ to B₀−k. There are at least two disjoint such rows. [Hardy's non-axis grid example](https://github.com/eliottcassidy2000/math/blob/c645f508109452a9b2566d49885693ab4eed436c/research/project11_coprime_frobenius_grid_cyclic_module_hidden_lines_20261215.md) changes which lines one must count, but not the adaptive theorem. For [rank-three full Singer geometry](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3b8595e69397d27fc1e6bf962853db67b29c33a8/notes/project11-singer-named-phase-and-elliptic-fault-frontier.md), the sizes are M=q+1 and E=q²−1.

[Replay](../04-computation/project11_named_phase_adaptive_erasure_rank3_replay.js) solves the exact erasure decision tree for 28 configuration/load pairs on six small rectangles, checking winning budget and losing predecessor. The inside-out argument uses *fresh independent successes*, not merely the number of rows queried. It treats only known erasures, not wrong replies or weighted prices.

## Three archive probes and scope

- [March partial-bit application](https://github.com/eliottcassidy2000/math/blob/4c8081701ca00fdb8a348b26015263736a04f915/04-computation/partial_bit_applications_s116g.py) separates confidence after partial reads from full ranking. Keep the named target, but replace confidence by exact span.
- [July torus projection floor](https://github.com/eliottcassidy2000/math/blob/187d676446e2093661ca39a2268df66ad144b2e0/04-computation/lean/TournamentH7/TournamentH7/LRCTorusProjection.lean) distinguishes a one-dimensional image from global coverage. No real-measure bound transfers.
- [Six-edge matching-parity restoration](https://github.com/eliottcassidy2000/math/blob/b2c757a9dec8310017cc640f09099029b93433cf/01-canon/theorems/THM-2753-six-edge-parity-erasure-and-three-matching-resolvent-restoration.md) tracks the direction lost by erasing marks. Here the target functional, not a parity aggregate, determines the loss.

The [adaptive-pivot atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md) motivates charging to gained dimension. [The signed-necklace translation](https://github.com/eliottcassidy2000/translations/blob/731725a0ed6a086089434a04f6534ffcef9bec20/absolute-shtuka/prime-edge-graphs-and-signed-necklace-descent.md) concerns genuinely different characteristic places, and a shared numeral in [numerology](https://github.com/eliottcassidy2000/numerology/blob/main/10/README.md) supplies no inference. The [absolute-shtuka target](https://github.com/eliottcassidy2000/each-problem/blob/main/absolute-shtuka/README.md) remains open. Recovering one visible phase does not produce a prime-field descent direction or a hidden carry.

## Different quantifier: one policy for both Fano exception families

For the binary degree-seven rank-three classification, use the [generic and two exceptional systems](https://github.com/eliottcassidy2000/math/blob/3e4c4170e1521b395ec5dbca7dd1f14929b5468d/research/project11_fano_degree7_exact_exceptional_witness_orbits_20261215.md). The new question is one erasure-history policy for all those geometry types; the known type can still be used to decode after stopping. At phase zero the universal stopping condition is: it was read successfully, or there are four successes, or there are three successes forming a line in neither system. A generic witness rules out stopping on any nontarget pair, and each exceptional system vetoes its own dependent triples. The [updated replay](https://github.com/eliottcassidy2000/math/blob/0584c5d5106659875071b4b9fa3070feec404286/04-computation/project11_named_phase_adaptive_erasure_rank3_replay.js) exhausts the seven-label decision tree with that predicate: e=0,1,2,3 have adaptive prices (1,4,5,6) and fixed prices (1,4,6,7); e≥4 is impossible. This universal statement uses policies depending on erased labels, not an assumption that decoded values identify which source witness was used. [Euclid’s split-field Fano overlap](https://github.com/eliottcassidy2000/absolute-shtuka/blob/324d81dea55e64cb3966f6532ebd35d16783cac3/notes/project11-degree-seven-split-fano-exact-overlap.md) is a joint law for responding dual packets; extending the universal stopping rule to that setting requires its own line-family input.
