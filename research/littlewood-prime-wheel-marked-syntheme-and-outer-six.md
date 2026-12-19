# The six missing prime-wheel sites carry a marked S₆ syntheme

The [archived wheel replay](https://github.com/eliottcassidy2000/math/blob/232ea7813ece4c25ebaccac1d43f5c95b3f855eb/05-knowledge/results/nim39_fraction_dynamics_20261210/gilbreath_wheel_fronts.py) identifies the zero-pay left extension at 18,540,463. The link to S₆ is not merely the cardinality six: the holes have a naturally marked perfect matching, and its outer image can be calculated exactly.

Use 18,540,479 as origin. Trial division through the square root gives the prime offsets (-16,0,2,12,14,18,20,24) on [-16,24]. The 2,3 wheel admits the residues 0 and 2 modulo 6. Its missing offsets are precisely the adjacent wheel pairs

    (-12,-10)  (-6,-4)  (6,8).

Only the last pair is missing before extending to -16. The full half-gap row (8,1,5,1,2,1,2) folds to apex 3. The prefix payment is exactly zero: its half-gap row (8,1,5,1,2,1) folds through (7,4,4,1,1), (3,0,3,0), (3,3,3), (0,0), (0).

## Which data the outer chart retains

A duad is a pair of holes; a syntheme is a perfect matching of their complete graph; a pentad is a decomposition of all fifteen edges into five synthemes. The classical exceptional action is the action of S₆ on the six pentads. Enumerating the fifteen matchings and six pentads shows each syntheme occurs in precisely two pentads, and each pair of pentads shares precisely one syntheme. The wheel's three paired holes therefore specify a **pair of pentads**, not a choice of two physical holes.

The old pair gives one more exact mark. Any duad of the wheel syntheme occurs in two other synthemes. The corresponding pairs of pentads partition the four pentads outside the dual pair: a pentad cannot contain two synthemes using the same duad. The three choices of marked wheel duad give all three different pairings of that four-set: if two choices yielded the same pair of pentads, their unique common syntheme would contain two wheel duads and hence be the wheel syntheme, a contradiction.

For a replay, number the holes increasingly, sort each matching lexicographically as three edges, sort the 15 matchings, and sort the pentads lexicographically as lists of indices before numbering 1 through 6. The wheel syntheme maps to {1,3}; its three marks give respectively (26)(45), (24)(56), (25)(46), here denoting pairings of the complement. Swapping only the old holes 6 and 8 (offsets) acts on the pentads as (13)(25)(46), three swaps rather than one. Thus forgetting the old pair while keeping the wheel matching leaves exactly three refinements, not a two-state loop. Keeping the marked matching has stabilizer order 16, versus 48 with the mark erased. Its outer image preserves the pair of pentads and the pairing of the other four; that stabilizer also has order 16.

## What this does and does not identify

This is a change of coordinates on an abstract six-point permutation action. It does not preserve the physical order of offsets or implement the Gilbreath fold; in the physical order the old swap is not an order-preserving operation. The geometric 2→6 increase and the zero payment are verified against the prime block, not inferred from S₆. S₂ instead has trivial automorphism group because its only nonidentity element is forced to be fixed. In group terms the conjugation map loses its whole center at S₂, whereas it is injective with index-two image at S₆. The “other sizes loop” comparison is precisely the completeness of the other symmetric groups, not a statement that the wheel itself advances an automorphism tower. See [Simon Thomas, The Automorphism Tower Problem, §1.1](https://sites.math.rutgers.edu/~sthomas/tower.pdf).
