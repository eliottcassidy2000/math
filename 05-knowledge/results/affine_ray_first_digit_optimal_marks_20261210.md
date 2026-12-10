# Affine-ray marks: exact digit reduction, extremal placement, and splitting

2026-12-10. Extends Euler's order-four even-syndrome calculation to any phase divisor, then determines every optimal mark placement at every nontrivial phase depth, for any finite affine plane.

## Integral inverse for line coordinates

Let q be the order of any affine plane, and work modulo q. A prescribed row of line sums z_d for each parallel direction d is attainable if and only if:

1. Each row has the same total H modulo q.
2. At each point x the sum of its q+1 incident values z_d(l_d(x)) equals H modulo q.

Necessity follows by counting each other point once and the point x itself q+1 times. For sufficiency choose integer lifts of all rows with identical integer total H (one entry per row can be adjusted by a multiple of q). Set
`f(x)=(sum_d z_d(l_d(x))−H)/q`. This is integral by (2), and its sum over a line in direction d is its own prescribed value: its q identical parallel terms contribute qz, while each other direction contributes H once and subtraction contributes −qH. This gives a literal integer inverse on the congruence lattice.

In particular impose total zero. Let d divide q and allow nonzero sums only in d·(Z/q). Dividing the line data by d identifies attainable rows with the following code over R=Z/(q/d): each row totals zero, and the q+1 pointwise values sum to zero. If only some lines were weakened from exact zero to a multiple of d, take the subcode supported on those lines. This is an exact reduction, not just a necessary parity check.

## Optimal marks at every phase depth, with an explicit split

Fix a missing direction v. A set of marked points P weakens a line constraint in a tested direction exactly when the line meets P. Work in **any affine plane of order q**, at phase modulus q, with marked lines allowed multiples of d, where d is a proper positive divisor of q. Put m=q/d and impose total zero. Initially omit all constraints in direction v. Adding it means unmarked v-lines are forced to zero and marked ones may still carry multiples of d. Then:

**The largest possible degree loss is m^(q−1). It occurs exactly when P is one complete line in direction v. At each of these maximizing marks the readout splits integrally modulo q.**

For the initial constraints the line-sum identity forces every omitted line sum to be a multiple of d. After dividing, its row is zero-sum over Z/m. The relative index from adding the missing direction is exactly the order of the image of this row on the unmarked v-lines. It is at most m^(q−1). If P meets j≥2 distinct v-lines, at most q−j coordinates are read, too few. If it meets no line then the initial tests are zero and the missing direction is redundant. If P lies on one line but fails to fill it, use a hole on that line: no other direction through that hole touches a mark. Hence the line-sum identity makes the omitted row zero there, so the unmarked read has at most m^(q−2) possibilities.

If P fills one v-line, it meets every line of every other direction. For any desired zero-sum missing row r in (Z/m)^q, select one point on every missing-direction line and assign it the value d times that line's coordinate of r modulo q. Set other cells to zero. The total is zero and every nonmissing constraint is satisfied because each cell is already a multiple of d. This assignment is a homomorphism, supplies every row, and splits the readout. Restriction away from the one marked v-line is bijective on zero-sum rows, proving equality. At m=p every maximal visible digit can thus lift with order p, in contrast to Gauss's nonsplit partial-mark examples.

For q=4,d=2 the unique maximal shapes are the four entire missing-direction lines and the loss is 8, agreeing with Euler's census. For q=9,d=3 the nine maximal shapes each give 3^8. For q=8,d=2 the eight maximizing lines each give 4^7 and the whole order-four phase group splits. These examples are incidence statements; realizing a chosen phase order as an arithmetic unit group is separate. This does not classify all submaximal losses.
