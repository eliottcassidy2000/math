# Classifying every equality case of the column-bounded prime frontier law

The [Eulerian frontier bound](https://github.com/eliottcassidy2000/math/commit/d0411c5f85af12830db97ee1ca86610cc8ae649d) gives a sharp spectral rate for any odd prime p whenever the *aggregate* row and column counts are at most their fair mass, even if columns of individual slices might have surpluses. Here we classify all gates attaining it. For p≥5 they are exactly the canonical single affine edits and dihedral companions, even in this wider class. In particular every equality gate has just one collision globally. Together with the [all-prime affine calculation](https://github.com/eliottcassidy2000/math/commit/9076be8b52c875d069cfec95173b378963ce13f1) this gives the count 2p²(p−1) M(2p)^(M−1), M=p^(R−1). Aggregates with column surplus remain outside this statement.

## Equality in the sorted path can lose only one pair

Use the augmented Eulerian graph of the cited proof and put zero at ground. Equality makes the sorted Perron vector the grounded-path positive ground state, so its values are all strictly increasing away from zero. Every cut between successive values has conductance exactly one; every edge spans just one such cut, since spanning two positive gaps would give a strict squared-difference cross term. Thus the augmented graph is a unit path in the symmetrized conductance. Since the directed graph is Eulerian, the net flow across each edge of this tree is zero. Each direction on the unit path therefore has multiplicity exactly one.

The ground vertex has exactly one incoming edge. On the unaugmented matrices the total lost row mass is therefore exactly one. That mass is the number of unordered pairs of alphabet points whose outputs collide, summed over the slices. Hence exactly one slice has a collision; it has one double fiber, one missing image, and no other defects. This also shows that individually column-surplus slices cannot secretly appear in an equality gate by balancing their totals.

Each permutive slice contributes a nonnegative form (1/2)∑ P_ab(v_a−v_b)² on the fixed Perron vector. The sole defective slice is individually column-bounded by its one-collision autocorrelation. Its own symmetrized Dirichlet energy is already at least the full path gap times ||v||² (the ordered-cut proof holds for every nonnegative test vector). For equality every permutive companion must contribute zero. Distinct Perron coordinates force each companion's folded matrix to be pI. Preserving the unit-distance cycle means it is dihedral.

## Read only the defective row to recover the local slice

Normalize the collision's inputs to 0,1 by a common affine change of address units; translate output values so their common value is d. The ground-adjacent increment is now the folded distance 1. The defective row of the path matrix has exactly p−2 unit-distance output edges, one nonunit-distance output edge, and one lost edge. In original terms, read the p unordered unit edges on the cyclic input clock. One is the lost edge {0,1}. Going around the other way gives the closed sequence

    d, g(2), g(3), ..., g(p−1), d.

All its p−1 visited values are distinct except for the closing repetition, and they are exactly the image (all alphabet symbols except one missing value). Exactly p−2 of its edges have unit length. Those are distinct, so they use *every* available unit edge of the output cycle with the missing value deleted. That graph is a path. Thus the unique nonunit edge is the chord joining its two endpoints, of distance 2.

The column deficit is the folded distance from the double image d to the missing value. In the equality path the row and column deficit are both at increment 1, so d is one endpoint of the output path. Starting at d, the output sequence either walks that path first and takes the missing-vertex chord last, or takes the chord first and then walks the path in reverse. In either case filling the lost input position with the adjacent missing output turns the slice into an affine progression of slope +1 or −1 in these units. This is exactly a single affine edit. The p=3 case reduces directly to the sole folded increment and admits the analogous slice description; the stated labeled count uses p≥5 for uniqueness of the affine base.

Thus the Eulerian sorted-cut geometry does more than find the best rate: the single row touching the marked grounded endpoint reconstructs the actual local equality rule, up to the two orientations and the two choices of which preimage had been edited.
