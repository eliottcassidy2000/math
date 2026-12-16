# The leading physical cost of independent Witt return rails

The [closed-form rail count](https://github.com/eliottcassidy2000/math/blob/276c1f1b7cc346bc22532cf58ba99aeac6c10a2e/research/rh-witt-rail-count-closed-form-and-direct-coloring.md) minimizes the *number* of rails. A different resource is their total length. A color class with largest degree j needs a return rail of length L(j−1) in the [shared-return construction](https://github.com/eliottcassidy2000/math/blob/cc69679b9f6b3550d7274499c690407635025006/research/rh-witt-shared-return-linear-degree-tournament.md), with L the common clock period. Minimize the sum B of the largest degrees of the nonempty color classes; multiplication by L and the one-unit-per-class correction then price the rail steps. Count distinct vertex rails, as in that construction. This is a weighted objective on the independent raw-tap architecture, not a universal bound on representations of Witt coefficients.

Put M=p^(floor(k/2)+1), N=M floor(D/M) and q=floor((D+M)/(2M)). Suppose D≥M. High taps are the multiples of M. The first q are a clique: if q≥2, their two largest have sum (2q−1)M≤D. We claim that the exact minimum B_H for **high taps only** is
    B_H = N + M q(q−1)/2.
Indeed there are q distinct classes for the first q high taps. The class of N has cost N: if it contains a high-clique member, the other q−1 clique members cost at least M+⋯+(q−1)M, while if it contains none all q must still be paid for. For attainment, put each of M,2M,…,(q−1)M alone. Put all high taps at least qM on the last rail. Its first possible conflict would have degree sum (2q+1)M>D. The construction attains the lower bound. This also proves the full optimum for k=1, where no low taps are present.

## All taps: sharp leading cost, with an explicit finite bracket

Let U be the largest low degree present (zero if there is no low tap). All low taps form an independent set. Thus the full optimum satisfies
    B_H ≤ B ≤ B_H + U.
For odd k with q≥2, an alternative upper bound is B≤B_H + max(0,U−M): combine all low taps with the singleton high tap M. Its valuation only just clears half, so its sum with any low valuation is at most k. This can save a rail even when counting its length.

In particular, uniformly for D≥M,
    B = D²/(8M) + O(D).
At fixed p,k the leading constant 1/(8M) is sharp; it follows from a pairwise conflicting set that is already part of the physical system, not from multiplying the number of rails by a worst-case length. At high precision M comparable to D, keep the exact finite bracket rather than using the leading constant. The bounds use no perfect-graph black box.

Keeping independent factor taps therefore has a genuinely quadratic degree cost in this disjoint shared-return architecture at fixed p,k, despite the linear degree cost when computing ordinary coefficients first. This is analogous to the distinction in the [Sudoku–tiling report algebra](https://github.com/eliottcassidy2000/math/blob/1bff59c1e144898e5ad23fa24e2044d002ef0760/research/sudoku-tournament-20-32-52-64-one-mark-multiplication.md): a compact linear read and independent composable marks are different resources. The result does not limit alternative constructions that share vertices between rails or use a different coefficient read, and it does not provide an RH tensor height estimate.
