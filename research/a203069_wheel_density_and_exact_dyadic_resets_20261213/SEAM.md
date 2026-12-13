# A 64-row seam improvement requires at least 29 changed rows

This strengthens [Hadamard's 28-row displacement lower bound](https://github.com/eliottcassidy2000/math/blob/49cde1824a29508f91b8e345c1096e5b70d128dc/research/a203069_aperiodic_offsets_and_additive_seam_displacement.md) by removing the first borderline shell. It is a restriction on local search around every three-bit pullback, not a new lower endpoint for the unrestricted 216–224 bracket.

Fix a 64-row pullback mask with eight bad fibers, each an affine coset of the same three-dimensional binary space D. Change exactly 28 rows. Let t_a be the changed count in fiber a and d_i the nonzero correction at row i. Denote by z the count of changed rows with d_i restricted to D zero, and by M the number of closed cross-fiber pairs of changed rows for which the two endpoint corrections do not both flip that comparison.

## The budget forces many fully active rows

A solo correction contributes at least 24 net errors; if it vanishes on D, it contributes 32. A baseline-good pair of changed rows can cancel two solo errors only when both corrections flip it. A baseline-bad pair cannot help. As in the original exchange bound,
`Δ ≥ 28(24−28) + sum_a t_a² + 8z + 2M`,
where Δ is the change from 224. The smallest sum of squares for 28 in eight bins is 100. If Δ≤0, then `8z+2M≤12`. In particular z≤1 and M≤6.

Call a changed row active if it flips its end of **every** cross-fiber pair to another changed row. Each of the M exceptional pairs can make at most two rows inactive. There are at least 28−12−1=15 active rows with nonzero restriction to D.

## Align the fiber planes

For an active row with nonzero restriction, its flipping set in any other fiber has just four points. If any fiber contained at least five changes, every active nonzero row would have to belong to it. A fiber only has eight rows, contradicting the count 15. Thus all t_a≤4.

Each fiber must be nonempty. If an empty one remained, all seven other fibers would have four changes, putting sum t_a²=112. The budget would then force M=z=0. Every changed row would be active and nonzero. Its restriction to D would have to agree with the planes of all other occupied fibers, as in the argument below, which excludes two distinct active fibers even when there are only seven occupied fibers: two distinct affine functions on F₂³ cannot agree on five occupied fibers and differ only on the two excluded anchor fibers and possibly the one missing fiber, since that gives weight at most three. We can therefore run the following argument with either seven or eight occupied fibers.

At least four fibers have four changed rows. Each such four-set lies in an affine plane of D because it is contained in the flipping set of some active nonzero row outside that fiber; it equals that plane. The restriction of every active nonzero correction must agree with the unique nonzero plane normal for all full fibers except possibly its own. If two active nonzero rows lie in distinct fibers, at least two full fibers lie outside both; comparing there makes their restrictions coincide. Since 15 such rows occupy at least four separate fibers, they all share one normal τ. Moreover, in each occupied fiber all changed rows have the same τ-coordinate, say s_a, by reading from an active nonzero row of another fiber.

## A common normal is incompatible with activity in two fibers

Choose a linear splitting of the address space as D⊕F₂³. For an active row i in fiber a, let ℓ_i be its other, three-coordinate covector. The active condition for every other occupied fiber b is
`ℓ_i(a+b)+s_a+s_b=1`.
The affine function b↦1+s_a+ℓ_i(a+b) therefore agrees with s_b on all occupied fibers except a, where it equals 1+s_a. Two distinct active fiber choices force the difference of their affine functions to be one at those two choices and zero at every other occupied fiber. At most one fiber is unoccupied. Thus a nonzero affine function on F₂³ would have weight two or three, impossible.

This contradicts ≥15 active nonzero rows. Consequently all 28-row changes strictly worsen the pullback, and any improvement needs ≥29 changed rows. The proof depends only on the starting comparison mask, so it applies after every comparison-invisible additive correction as well. In terms of [the A203069 reset lesson](README.md), counting a bounded disturbance alone was insufficient; separating the fibers and their linear parity histories removed the first permitted count.
