# Exact worst Syracuse fiber sizes through seven delays, over every width

The [all-fiber carry register](https://github.com/eliottcassidy2000/math/commit/713f5d98ff48da2982671bc3925f2165753b20ba) gives an all-width decision machine. Here is the exact maximum size of any residue fiber with d delays and g additional digits beyond conductor 3^k, maximizing over all k. Parentheses give the first width attaining the maximum when it is larger than one.

| d | g=0 | g=1 | g=2 |
|--:|--:|--:|--:|
| 4 | 2 (3) | 1 | 1 |
| 5 | 2 (3) | 2 (3) | 1 |
| 6 | 4 (6) | 3 (5) | 2 (5) |
| 7 | 5 (5) | 4 (7) | 2 (3) |

For d<=3 every full-conductor fiber is a singleton. The jumps from 5 to 6 delays are therefore not just more pair aliases: a four-way ambiguity first becomes possible at six. One extra digit does not necessarily reduce it to a pair.

**Certification.** Breadth-first expand states for s prospective equal-residue words. Sort the words lexicographically by their vectors of slot occupancies. As long as neighboring prefixes still agree, their next spend counts must be nondecreasing; after their first split no order condition remains on later counts. Store one split bit per pair of neighbors, plus all budgets spent and carry differences against the first word. The state graph is finite since each difference carry is bounded in modulus by 2(2^d−1). A terminal state requires all spends equal to d, all splits recorded, and every carry divisible by 3^g. Thus finite reachability, not a finite-width extrapolation, proves the upper bounds. Shortest accepting paths give the first widths. The largest disproof graph in the table is the test for six words with d=7,g=0 (100,381 states).

For instance at d=6,k=6, a fiber of normalized residue 612 modulo 729 consists of the four zero-based multisets

    (0,0,0,0,1,2), (1,1,2,2,3,4), (2,2,2,5,5,5), (2,3,4,4,4,4).

Leading empty slots preserve every realized fiber size when width grows. The table therefore also gives the eventual maximal fiber for each of its settings, even though the overall histogram changes with k.
