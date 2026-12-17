# The exact fixed noise budget for Petersen's closed-circuit color reads

Assume all Petersen pentagon readings are trusted; the goal is to recover everything any unsigned circuit can read, not the unavoidable cut phases. Under the [pentagon quotient and omitted-pair dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/0454f6018afca0e61b4c223b9fe381dfe68de182/research/petersen-perimeter-cycle-only-saturation.md), a compatible difference of circuit readings is a five-color vector x with sum zero, and the 10 possible hexagon readings, up to sign, are the pair sums x_i+x_j.

For k=2t+s+1, the least number of distinct hexagons that universally correct t wrong reads and s erasures is:

| Required distance k | Minimum hexagons | All optimal omitted-pair graphs |
|---:|---:|---|
| 1 | 4 | Nonstar trees |
| 2 | 5 | Five-cycles |
| 3 | 8 | K₅ with two disjoint edges deleted |
| 4 | 10 | K₅ |
| ≥5 | impossible | none |

Thus a single erroneous hexagon costs **eight** closed-circuit reads, versus **five** for one known erasure. Four reads suffice with trusted answers. These are not the physical-edge budgets for recovering additional phases.

## Lower bounds

For k=1 the rational rank is four, and the cited determinant test classifies the four-edge banks. For larger k, use the vector over F₂ having a zero at a chosen color and ones at the other four. It sums to zero and its nonzero pair readings are exactly the edges incident to the chosen color. This witness also occurs on actual Petersen edge data modulo 4: assign original edge weights 0 to the chosen color, 1 to every other color. Each pentagon reads 4=0 modulo 4 and each hexagon reads twice the corresponding pair class up to the common sign. Thus a universal bank must have minimum color-vertex degree k. It needs at least ceil(5k/2) edges; for k=2 this permits only a five-cycle at equality, and for k=3 only the complement of a two-edge matching. No color has degree five.

## Upper bounds

For any additive abelian coefficient group, a connected bank graph of zero pair readings forces x_i=±a by alternating along paths. If it has an odd cycle, then 2a=0, all five values become a, and the sum constraint makes a=0. If it is bipartite with part sizes 2 and 3, the sum is ±a, giving the same conclusion. Unique recovery after any k−1 erasures proves distance at least k and therefore correction for any t,s with 2t+s≤k−1.

* Deleting one edge of the five-cycle leaves a path on five vertices, of bipartition sizes 3 and 2.
* Deleting up to two more edges from K₅ minus a two-edge matching leaves at least six edges. A disconnected six-edge graph on five vertices is K₄ plus an isolated point, but the missing matching ensures no four-vertex subset was complete even before these deletions. The remaining graph is connected. A bipartite connected five-vertex graph with six edges must have parts 2 and 3.
* Deleting up to three edges from K₅ leaves at least seven. This cannot be disconnected or bipartite, since both classes have at most six edges here.

There are 12 optimal five-cycles and 15 optimal eight-read banks on named colors. This is a readout theorem for the Petersen auxiliary model, not an arithmetic prime-cancellation estimate.
