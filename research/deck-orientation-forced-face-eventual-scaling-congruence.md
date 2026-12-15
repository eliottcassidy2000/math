# The forced-face lattice gives the exact eventual scaling congruence

The [arbitrary-denominator deck examples](https://github.com/eliottcassidy2000/math/blob/5af6f811c0b7af3855ea7f4c8370096dc39e2f8b/research/deck-orientation-arbitrary-exact-scaling-denominator.md) show that the integer span of all available columns can hide a forced face. In any number of sheets the face lattice gives not merely a necessary congruence: **every sufficiently large permitted scale packs**, with an explicit cutoff. In five sheets there is a six-word stock with all individual sheet totals strictly interior, full integer span, and an obstruction at every odd scale. Together with [universal doubling](https://github.com/eliottcassidy2000/math/blob/956a3fba280a38229c835b182ca8f790a4695a19/research/determinant-cover-five-sheet-universal-doubling-in-stock-lattice.md), this characterizes the universal in-lattice multipliers as exactly the positive even integers.

## Face reduction and conductor

For any integer matrix A and finite nonnegative integer capacities n, form the image zonotope Z=A[0,n]. Drop zero-capacity columns. Let b be an integer target in Z. Its minimal face F has a linear functional ℓ exposing it, with the whole zonotope exposed by zero if appropriate. At any solution, columns with ℓ(v_i)>0 are used to capacity and columns with ℓ(v_i)<0 are not used, by maximization of ℓ on the box. Let f be the sum of the forced saturated columns with multiplicities, I the indices with zero pairing, and L=A_I Z^I their lattice. Put y=b−f and write δ for the order of y modulo L in (span_R L ∩ Z^d)/L. Every feasible integral scale h is a multiple of δ, since the same forced coordinates have values scaled by h. If I is empty, δ=1 and the vertex itself packs.

Otherwise y lies in the relative interior of A_I[0,n_I], so it has a rational preimage x with 0<x_i<n_i for all i∈I. To see this, take the image of the box center. Extend the ray from that image through y a small rational distance past y, still inside the polytope. The extended target has a rational preimage; a strict convex combination with the box center gives the desired x. When y is the image of the center use the center itself. Choose D divisible by δ with D x integral, and take z integral with A_I z=δy. Such z exists by definition of δ; no stock bounds are asserted on z.

Write a multiple h of δ as h=qD+rδ with 0≤r<D/δ. The free allocation qD x+r z is integral and has margin hy. Since D x is strictly between zero and D n_I, for all residues r it is inside the scaled box once
```
q ≥ ceil((D/δ−1) · max over i of
              {0, −z_i/(D x_i), (z_i−δn_i)/(D(n_i−x_i))}).
```
These two ratios express exactly the two capacity inequalities for each coordinate. Restoring the forced coordinates produces the full packing. Thus the scales form an additive semigroup containing all sufficiently large multiples of δ and no nonmultiples. In particular the persistent period is computed from the face lattice, while finite early holes require an actual capacity test. This argument does not claim the cutoff is optimal.

## Interior sheet totals can still expose a restrictive face

In the five-sheet model give each of the relative words
```
0000, 1101, 1011, 0110, 0001, 0101
```
one copy. Ask for two flips with relative margins (1,1,1,1); the corresponding positive sheet totals are (2,2,3,2,4), all strictly between zero and six. The integer span is full: subtract the zero-word column to remove the first coordinate, use 0001 to obtain e₄, then the difference 0101−0001 to obtain e₂, and use 0110 and 1101 to recover e₃ and e₁.

The exposed functional r₁−r₄ is zero on the first four words and negative on the last two. The target has functional value zero, so the last two can never be used, even at large scales. On the active four columns the first three relative bits are the even parity tetrahedron. Their unique fractional allocation is half of each; at scale h it is h/2 of each. Hence all and only even h work. The obstruction is a joint equality invisible to any single sheet's upper or lower bound. It also shows that universal doubling cannot be replaced by a universal odd scaling factor despite checking the whole stock lattice.

This remains a statement about the orientation model, not geometry with more sheets on the determinant cover.
