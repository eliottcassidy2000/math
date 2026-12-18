# Grouped faults give a hard Petersen check ceiling

The [Petersen mixed-fault frontier](https://github.com/eliottcassidy2000/math/blob/8af692aed18ba3f0bda411d45a6a22f16bfa7860/research/project-zeros-petersen-mixed-fault-frontier-and-asymptotic-check-gap.md) lets separately transmitted reports fail independently. Inspired by the [separate group-fault model for chord moduli](https://github.com/eliottcassidy2000/math/blob/f9b1571839db9b55a989693fec09ea5e83a61be1/research/erdos-square-read-grouped-faults-dickman-constant.md), now charge a fault per check type: copies of the same predicate up to complement form one group. Initially keep each retained physical coordinate as its own independent group, even if a newly appended check computes its value. Nonconstant checks only.

| Original physical columns | Check type | Maximum group distance | Minimum appended types at maximum |
|---|---|---:|---:|
| Six | Boolean | 258 | 511 |
| Five | Boolean | 257 | 510 |
| Six | XOR | 18 | 31 |
| Five | XOR | 17 | 31 |

Indeed, the 511 nontrivial unoriented cuts of ten states separate each given pair exactly 256 times; the 31 nonzero XOR forms of the five physical flags separate each nonzero difference exactly 16 times. Thus old pairs at physical minimum distance give the ceilings, and all checks attain them. The balance flag is an affine function of the other five on the fixed bank, so XOR forms on all six have the same available types up to complement.

To attain either XOR ceiling, every check hitting some minimum physical difference is forced. The minimum difference masks include all five unit masks in either case: these are the distance-one spokes in the punctured bank, or their paired balance-coordinate changes in the restored bank. Every nonzero form hits some unit mask.

For full Boolean checks, physical distance-two pairs form the connected Petersen graph, so each nontrivial cut hits a minimum pair. For the punctured bank, physical minimum pairs are the five spokes. The only potentially removable cuts are constant on each entire spoke. They descend to cuts of the five collapsed labels. Each two different collapsed labels has a pair of physical distance two (one edge from the outer pentagon or its inner-star complement). Therefore at most one omitted cut can separate any given collapsed pair. No two nontrivial cuts of a complete graph have disjoint separation sets: if the second is constant across every edge crossing the first, connectedness of that complete bipartite graph makes the second trivial. So at most one cut can be dropped. Any one nontrivial cut constant on each spoke works: it removes no unit-distance protection and costs at most one unit elsewhere. This gives 510, rather than 496 obtained by inspecting only the closest pairs.

If the original flags are instead *also* grouped with their respective appended copies, all measurements are drawn from the same 511 or 31 types. Then the maximum is 256 (Boolean) or 16 (XOR), with all available types needed somewhere: omitting any type reduces the distance of at least one pair. The earlier unbounded growth in distance depends on independent report-level faults; duplication cannot restore it when an entire type fails together. As usual a mixed budget of t wrong groups and e erased groups needs group distance at least 2t+e+1. This is for the stated comparison bank and neither assumes shared physical sensor corruption nor implies mixed-characteristic descent.
