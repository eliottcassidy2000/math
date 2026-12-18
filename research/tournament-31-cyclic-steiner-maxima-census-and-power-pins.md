# Count of maximum cyclic packings and the six-power lock at 31

The [translation-chart maximum is 23](./tournament-31-cyclic-steiner-maximum-23.md). The same exact capacity search gives **2232** distinct multisets of distance-signature types at that maximum. They lift to **56935875583504531062784** unordered physical cyclic banks on the labeled translation chart. This count does not quotient by affine maps on the labels. There are also **at most eleven sheets if Littlewood's six power sheets are prescribed**. The existing [eleven-sheet bank retaining all six](./tournament-31-eleven-cyclic-steiner-omission-banks.md) therefore attains the maximum under that restriction, even though the unrestricted maximum is 23.

## Count without duplication

At a node of the maximal search, the chosen signature is a deterministic function of remaining capacities and target size. Any candidate type multiset decides exactly which zero, one, or two types containing that signature are to be selected. Remove that signature after branching on these types (with repetition allowed, but choices unordered). Therefore each multiset is counted once, by induction. The output bins are:

| Distinct signatures used | Types used twice | Number of multisets |
|---:|---:|---:|
| 62 | 0 | 40 |
| 62 | 1 | 20 |
| 63 | 0 | 240 |
| 64 | 0 | 540 |
| 64 | 1 | 90 |
| 65 | 0 | 1067 |
| 65 | 1 | 235 |

For each signature used once choose one of its two translation orbits. For each used twice assign its two orbits to the two named type occurrences, also two choices. If a type occurs twice, swap its two provisional names without changing the bank; this free involution divides by two. The sign groups acting on different duplicate types are disjoint; no third occurrence is possible. Thus a row with parameters (u,j) contributes 2^(u−j) per multiset. Summing the table gives the stated labeled physical count.

## The six pinned sheets

In the same signature ordering as the standalone replay, Littlewood's exponents (1,3,5,7,11,15) have types (55,52,48,52,48,55). To obtain these IDs, develop the field triples {x,y,x⊕y} for nonzero field labels using the irreducible polynomial t⁵+t²+1, take their nonzero multiplicative logs multiplied by the prescribed exponent, and look up the sorted undirected distance signatures. This is the direct generation in the eleven-sheet proof, not a search over isomorphism classes. The three types occupy fifteen distinct signatures and use both copies of each. Erase those fifteen resources at the outset. The exact search excludes six additional sheets in 46 nodes. If a larger pinned bank existed it would contain six additional sheets, so eleven is sharp. The [standalone replay](tournament-31-cyclic-steiner-maxima-census-and-power-pins-replay.cpp) also verifies the 23-sheet census.

In particular a maximal cyclic bank containing the six field-power sheets cannot be reached merely by adding more sheets to those six. To access the 23-sheet range one must change at least one of the source sheets. These are labeled block-packing statements, not an assertion about noncyclic omission banks or prime gaps.
