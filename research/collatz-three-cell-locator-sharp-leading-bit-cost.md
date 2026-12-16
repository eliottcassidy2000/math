# The fast plus-rail locator needs three logarithms, not just one

For the plus-rail square of radius R+2 in the [two-bad-cell aperture theorem](https://github.com/eliottcassidy2000/math/blob/214061e5a7244994fbc8a9a883278e7cfdfd618c/research/collatz-two-bad-cells-fast-locator-apertures.md), the worst-case bit cost of deciding the break class is **3 log_2 G + O(1)**. Up to two physical cells may return arbitrary answers, and a reader may not reuse a bit. The result is for the stated G-band family, not a bound on stopping times. For G≥3 an explicit lower bound is
```
max over positive integers g1+g2+g3=G of:
    (floor(log_2 g1)+1)+(floor(log_2 g2)+1)+(floor(log_2 g3)+1).
```
This matches the published upper bound 3 ceil(log_2 G)+20 to an additive constant. For example, at G=1024, block sizes 512,256,256 force at least 28 bit reads.

## Read structure used

There are exactly three cross-band cells, denoted C1,C2,C3. At any queried bit in one of them, the two possible break classes can differ within at most one band; the response may vary freely with the band. In every other cell, each queried bit has a fixed background answer outside at most one named band. These are the guard and class properties in the aperture theorem; no particular threshold order is needed for the lower bound. Each cell is the underlying fault domain. In particular, multiple reports from one corrupted cell may all be wrong together. This is the same observation-layer distinction as in [shared-edge versus independent faults](https://github.com/eliottcassidy2000/abstract-structures/blob/d17d00df2eac46641ef5d94ed727c97aaeefb64d/concepts/exact-vs-noisy-traces/dual-face-shared-edge-faults.md), not the independent two-report game.

## Three disjoint survivor sets

Partition the G named bands into positive disjoint groups of sizes g1,g2,g3. For group i maintain a set S_i of bands for which **both break classes** remain feasible if C_i is the one honest cross-band cell. The other two cross-band cells are then allowed to be entirely corrupt. All other cells are required to be honest in all these hypothetical worlds.

* When C_i is queried, only S_i has to satisfy its answer. Drop the at most one band in which that query differs across classes. On the rest the bit is class-independent; choose the answer retaining the larger side. Thus |S_i| becomes at least floor(|S_i|/2). The other groups are unchanged because in their respective worlds C_i is corrupt.
* On a local query, answer background. Drop its at most one affected band, which belongs to at most one group. This also leaves at least floor(|S_i|/2) in the affected group, and all other groups remain unchanged.

This is a legitimate adversarial transcript: for any surviving band of group i, both classes can realize it with exactly the same designated pair of possibly corrupt cells, independent of which bit is queried next. No switching of faulty cells within a hypothetical world is needed. A correct decision therefore requires emptying every group. Each bit is charged to at most one group, and after q_i charged reads group i still has at least floor(g_i/2^q_i) survivors. The displayed bound follows. This is stronger than counting leaves, which only charges one logarithm and cannot see persistent source faults.

Exactly the same proof applies with f errors and precisely f+1 cross-band cells meeting these two read-structure properties: partition into f+1 groups and charge one logarithm per group. It does **not** give a coefficient of three for the minus-rail R+3 square, which has five cross-band cells. There, a hypothetical world still needs at least three honest cross-band cells, so this particular disjoint assignment cannot be used. Whether the spare cells improve the leading coefficient is a separate problem.

Archive transfers: the [channel-local correction card](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/exact-vs-noisy-traces) keeps the fault domain explicit; the [Petersen triple substitution](https://github.com/eliottcassidy2000/math/blob/b1f3262d3ce34ef8f139c561c22abe4d4e909c6e/research/collatz-petersen-one-triple-read-sharp-seven.md) warns that allowing a genuinely cross-group read changes the budget; the [named-versus-unmarked checkpoint construction](https://github.com/eliottcassidy2000/math/blob/949732c71b20c9372c8afd522795d83436d29455/research/collatz-sharp-interior-peak-for-programmable-checkpoint-residues.md) illustrates the separate question of forcing a physical return on one orbit.
