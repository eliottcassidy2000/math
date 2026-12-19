# The odd mirror's full mod-four bit is a pivot test on the owner tournament

Let a tournament on 2m+1 vertices have an involutive anti-automorphism with unique fixed vertex c. Each other vertex belongs to a mirror pair, with a bit selecting its representative. Keep the [owner tournament](https://github.com/eliottcassidy2000/math/blob/b3553b41fb00dcace92ba21724d90401c83b17cf/research/riemann-chan-pak-mirror-path-owner-tournament.md), the preferred bit for each owned arc, the bit selected by c→pair, and the bit selected by the middle seam pair→its mirror.

The number h of full Hamiltonian paths satisfies h≡1+2B mod 4, where B is the parity of the following **signed pivot orders**:

1. Take any nonempty ordered subset of distinct pairs. Its adjacent steps in the owner tournament must run backward for a prefix and forward thereafter (either part may be empty).
2. At the turning pair, the incoming and outgoing comparisons must require the same bit. At the left endpoint replace the nonexistent incoming comparison by c→pair; at the right endpoint replace the nonexistent outgoing comparison by the mirror seam. A one-pair order compares just these two marks.

Thus one fixed vertex removes the even-order obstruction in a way that the full Hamiltonian-path count can read through a single compatibility test per eligible order. It does not assert that all odd counts occur.

## Proof

By [Grinberg–Stanley's odd-cycle expansion](https://arxiv.org/html/2307.05569#S7), h is 1 plus twice the number of odd directed cycles modulo 4 (terms containing two or more nontrivial cycles have factor 4). Reflection followed by cycle reversal pairs all nonfixed odd cycles. Each fixed cycle contains c: its odd vertex set cannot be invariant under a fixed-point-free involution. Starting at c it is uniquely of the form
    c, v1, ..., vk, α(vk), ..., α(v1), c.
For a fixed pair order there are k+1 binary constraints on k bits: the initial c arc, the k−1 owned adjacencies, and the middle arc. Exactly half of the assignments cancel mod 2 whenever a bit is not constrained (pair completions by flipping a free bit); if inconsistent the contribution is zero as well. Both endpoints have a constraint. An interior pair is unconstrained precisely when it sees a forward step followed by a backward step: the owners then lie on the two outside neighbors. So the orders with every bit constrained are precisely the backward-prefix/forward-suffix orders. Such an order has exactly one double constraint, at its pivot, and all other bits are determined once. It contributes exactly one fixed cycle if the pivot marks agree and zero otherwise. This proves the criterion, including the endpoint conventions. It agrees with a direct Hamiltonian subset DP in 512 random signed lifts of 3, 5, 7 and 9 vertices.

The read can also be viewed as two disjoint directed owner paths emanating from the pivot: their ends supply c and the seam. Unlike the even mirror-fixed path calculation, it reads compatible *partial* orders, not merely Hamiltonian orders of the owner.
