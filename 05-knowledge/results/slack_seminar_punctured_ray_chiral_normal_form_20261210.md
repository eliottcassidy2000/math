# The optimal punctured-ray triples have one shape and two orientations

Shannon's exact census found 98 triples of distinct $\mathbb F_8$ directions whose nonzero rays miss just 28 plane boxes. The 98 are not unrelated: they form two free orbits of size 49 under independent nonzero rescaling of the three coordinate axes, and one orbit if coordinate permutations are allowed. A transposition interchanges the two orientations. Cyclic rotation does not.

To see this from the census, use Euler's minimizing triple, given by slope pairs $(1,1),(2,3),(7,2)$ in the binary-coefficient field model. Here a pair $(a,b)$ means direction $(1,a,b)$. Coordinate scalings, modulo the common scalar, give a group of order $7^2$. Every direction in this triple has all coordinates nonzero. Thus the stabilizer of any individual direction in the reduced scaling group is trivial. A subgroup fixing a three-element set of directions acts on that set, and a 7-group cannot act nontrivially on three elements. The orbit of the triple therefore has size 49.

Normalize one direction to $(1,1)$ by rescaling the second and third axes and record the remaining pair of slope pairs. Doing this in each of the three ways, the sets of possible normalizations for the original and its mirror (swap axes two and three) are:

| Original | Mirror |
|---|---|
| $(2,3),(7,2)$ | $(2,7),(3,2)$ |
| $(5,6),(6,7)$ | $(6,5),(7,6)$ |
| $(3,4),(4,5)$ | $(4,3),(5,4)$ |

There is no common normalization, so the mirror is in a different scaling orbit of size 49. Since the deficit is invariant under both operations, these exhaust the 98 minimizers in the [exact census](slack_seminar_three_punctured_rays_blocker_exact_deficit_20261210.md). The group $S_3$ acts on the pair of orbits; the transposition swaps them, so its even subgroup fixes both. Equivalently, the two orientations can be displayed by the rotation-orbit construction with directions from $(1,2,7)$ and its mirror $(1,7,2)$.

This classifies only the optimal whole punctured-ray designs. It leaves unrestricted 21-site coverings between the previously proved lower and upper budgets. The symmetry distinction applies even though the optimum reading count and the number of missed boxes do not distinguish the two orientations.
