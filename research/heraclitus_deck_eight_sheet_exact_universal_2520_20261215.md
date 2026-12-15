# Eight sheets: the exact universal stock-lattice multipliers are the multiples of 2520

This sharpens the [dimension-uniform lower-cube period and rounding bound](https://github.com/eliottcassidy2000/math/blob/315428abee2569c5fe0c5c89a439e79298e887c2/research/heraclitus_deck_orientation_universal_eventual_period_cube_exponents_20261215.md) and continues [Nemenyi's exact seven-sheet argument](https://github.com/eliottcassidy2000/math/blob/2c5691d43c8186d5060c968bc562b454d5b02f71/research/deck-orientation-seven-sheet-sharp-stock-multiplier-sixty.md). At seven relative bits (eight sheets), **exactly the positive multiples of 2520 are universal** for arbitrary integral capacities and stock-lattice targets. There is no extra small-scale gap. No additional geometric sheets are being asserted.

## General criterion: full fractional support buys the whole correction

For d relative bits let E be the lcm of the exponents of the affine basis cokernels of the (d−1)-cube. Let Δ be a bound for all absolute nonzero affine minors of the d-cube, including smaller minors with the total row. Then the following sufficient condition holds:
```
E divides h   and   h ≥ Δ(Δ−1).
```
Thus whenever E itself exceeds this bound (or is equal to it), the universal multiplier set is exactly the positive multiples of E. The forced face lower bound is in the linked period proof.

Given a bounded fractional packing of the integral stock-lattice target, take any vertex x of its fiber. Its nonintegral coordinates have independent columns: they are strictly inside integral capacity walls, so any dependence would perturb the vertex in both directions. If there are at most d such coordinates, subtract the integral contributions. Project the independent columns injectively onto the total row and the required number of bit rows. The period E kills the corresponding lower-dimensional basis quotient (pad a still smaller basis with independent unit bit columns). Therefore hx is integral and no repair is needed.

In the other case there are exactly d+1 nonintegral coordinates, a full affine basis B, and **every basic coordinate** is strictly inside its bounds. Every other coordinate is at an integral bound: at any vertex the whole non-bound set is independent and there is no room for another free coordinate. Set D=|det B|≤Δ. The unscaled basic coordinates have denominators dividing D and are not integers. Hence each has at least h/D slack on both sides after scaling.

The residual class of the scaled target modulo the B lattice lies in the quotient of the stock lattice by the B lattice. Its order is at most D. The nonbasic stocked words generate this finite quotient. For each such column, use the sign that takes that coordinate *inward* from its chosen bound. Those signed classes still generate the quotient, and in a finite group they generate it as a monoid: repeated addition produces inverses. A shortest directed route from the identity to the required class uses at most D−1 steps, since its partial sums cannot repeat. These steps are actual inward moves of nonbasic coordinates. They all fit in stock because the scaled capacity at each stocked coordinate is at least h≥D−1.

Cramer's rule gives a basic-coordinate correction of magnitude at most Δ/D per inward step: the numerator is another affine cube minor. The total loss of slack is at most Δ(D−1)/D ≤ h/D. After the moves, the residual is in the B lattice, so the uniquely corrected basic vector is integral, and the slack inequality keeps it within capacities. This argument needs neither a cyclic quotient nor a single stocked generator: several inward words can be used, but there are at most D−1 moves in total.

## Evaluate the constants for eight sheets

For seven binary coordinates, transform each bit row of a full affine minor to signs by subtracting the all-ones row after multiplying by two. The resulting 8×8 sign matrix has row lengths sqrt(8), giving Δ ≤ 8^4/2^7 = 32 by Hadamard. Smaller affine minors are covered by padding with independent unit bit corners.

The six-bit basis exponents divide lcm(1,…,9)=2520: the binary determinant bound is 9 as used in the linked seven-sheet proof. Its explicit simplex witnesses of orders 5, 7, 8 and 9 force the opposite divisibility, since lcm(5,7,8,9)=2520. Thus E=2520. In particular no seven-bit determinant census is needed: the elementary bound already gives Δ(Δ−1) ≤ 992 < 2520. The general criterion proves sufficiency at 2520 and every positive multiple, while the lower-cube faces exclude every other multiplier.

The relevant loss of information is exactly the forced-face distinction: the full stock lattice makes an inward correction possible in a finite quotient, but a lower-dimensional wall can prevent that quotient from using the extra stocks. At full fractional support, by contrast, the simple path length in the quotient is shorter than the scaled box slack.
