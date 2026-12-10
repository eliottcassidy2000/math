# Affine-ray marks: exact digit reduction and extremal placement

2026-12-10. Extends Euler's order-four even-syndrome calculation to any phase divisor, then determines every optimal mark placement on every field plane at the first surviving digit.

## Integral inverse for line coordinates

Let q be the order of any affine plane, and work modulo q. A prescribed row of line sums z_d for each parallel direction d is attainable if and only if:

1. Each row has the same total H modulo q.
2. At each point x the sum of its q+1 incident values z_d(l_d(x)) equals H modulo q.

Necessity follows by counting each other point once and the point x itself q+1 times. For sufficiency choose integer lifts of all rows with identical integer total H (one entry per row can be adjusted by a multiple of q). Set
`f(x)=(sum_d z_d(l_d(x))−H)/q`. This is integral by (2), and its sum over a line in direction d is its own prescribed value: its q identical parallel terms contribute qz, while each other direction contributes H once and subtraction contributes −qH. This gives a literal integer inverse on the congruence lattice.

In particular impose total zero. Let d divide q and allow nonzero sums only in d·(Z/q). Dividing the line data by d identifies attainable rows with the following code over R=Z/(q/d): each row totals zero, and the q+1 pointwise values sum to zero. If only some lines were weakened from exact zero to a multiple of d, take the subcode supported on those lines. This is an exact reduction, not just a necessary parity check.

## Optimal marks at the first surviving digit

Fix a missing direction v. A set of marked points P weakens a line constraint in a tested direction exactly when the line meets P. Work on the field plane F_q², q=p^k, k≥1, at phase modulus q, with marked lines allowed multiples of q/p and total zero. Initially omit all constraints in direction v. Adding it means unmarked v-lines are forced to zero and marked ones may still carry multiples of q/p. Then:

**The largest possible degree loss is p^(q−1). It occurs exactly when P is one complete line in direction v.**

Indeed for the initial constraints the line-sum identity forces every omitted line sum to be a multiple of q/p. After dividing, its row is zero-sum over F_p. The relative index from adding the missing direction is exactly the order of the image of this row on the unmarked v-lines. It is at most p^(q−1). If P meets j≥2 distinct v-lines, at most q−j coordinates are read, too few. If it meets no line then the initial tests are identically zero and the missing direction is redundant. If P lies on one line but fails to fill it, use a hole on that line: no other direction through that hole touches a mark. The pointwise identity makes the omitted row zero there, so the unmarked read has at most q−2 dimensions. These upper bounds do not use field coordinates.

If P fills one v-line, all other directions are unrestricted at the divided digit. Take v to be x=constant. For any zero-sum function h:F_q→F_p, write it as a polynomial of degree at most q−2 over F_q: the coefficient of degree q−1 in its unique representative of degree ≤q−1 is minus its sum. For each degree j≤q−2, x^j is in the F_q span of (y−a x)^j for a∈F_q. Indeed the coefficients of the x^i y^(j−i) monomials are binom(j,i)(−a)^i; restricting to nonzero binomial coefficients, the corresponding distinct monomials in a are independent functions because j<q. In particular i=j is present. Each power belongs to a zero-sum row space. The identity h(x) in the sum of the other zero-sum row spaces descends to F_p: all evaluation and sum constraints are defined over F_p, and scalar extension to F_q preserves their images. The integral inverse now lifts every such omitted row. Restriction away from a single v-line is bijective on zero-sum rows, proving equality.

For q=4 the unique maximal shapes are the four entire missing-direction lines and the loss is 8, agreeing with Euler's census. For q=9 the nine maximal shapes each give 3^8 and, for q=8, the eight give 2^7 in the abstract phase board. These wider examples are incidence statements; realizing a chosen phase order as an arithmetic unit group is separate. For q=2 the same proof applies (a zero-sum row is constant). This does not classify submaximal losses at all q.
