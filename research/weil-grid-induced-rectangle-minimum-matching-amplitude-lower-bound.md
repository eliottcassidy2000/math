# Two rows of squares already break the ladder minimum-matching budget

The [one-row ladder budget](https://github.com/eliottcassidy2000/math/blob/efa5f0ec59a21d77b0100664f64e382f62c3d1f8/research/weil-ladder-robust-all-minimum-matchings-exact-amplitude.md) is B+1 signed amplitude to keep unique cheapest matchings in every feasible named minor under independent integer edge perturbations in [−B,B]. It is essential to have only one row of squares: the minimum-matching model itself, not just the stronger all-cycle model, forces a budget approaching 2B+1 on two rows.

On a grid of **2a by 2b unit squares** the following lower bound is necessary for the signed amplitude A:
     
    A ≥ min( ceil((20B+2)/8), ceil(ab(8B+1)/(4(a+b))) ).

In particular a strip of 2 by 2m squares requires

    A ≥ ceil(m(8B+1)/(4m+4)).

For each fixed B this integer lower bound equals 2B+1 once m>8B. For 2 by 4 squares it is already at least ceil((16B+2)/12), which exceeds the ladder budget when B≥3. These are lower bounds, not optimality claims in two rows.

## Proof by named induced perimeters

A rectangle with both side lengths at least two has a chordless perimeter in the unit-grid graph: potential rungs end at an interior vertex unless one side has length one. The named minor induced by its perimeter therefore has exactly the two alternating matchings. Under independent bounded perturbations their cost difference ranges over all integers within B times the perimeter length of the baseline difference. Thus the signed circulation of such a rectangle must have magnitude at least 1+B times its perimeter length (that is, one plus B multiplied by the perimeter length).

Tile the board with disjoint 2-by-2 squares of faces. The individual circulations have magnitude between 8B+1 and 8A. When two adjacent blocks have opposite signs, their union (a 2-by-4 or 4-by-2 rectangle) has circulation equal to their sum. Its magnitude is at most 8A−(8B+1) and must be at least 12B+1. This forces 8A≥20B+2. Below the first threshold in the stated minimum, adjacent block signs must agree, hence every block has the same sign by connectedness. Their sums then telescope to the exterior, whose perimeter is 4(a+b). This forces 4(a+b)A≥ab(8B+1) and proves the second threshold. In a 2-by-2m strip the second threshold never exceeds the first, giving the simpler formula. In contrast to a ladder, the relevant perimeter ties here cannot be repaired by any chord in the named minor.
