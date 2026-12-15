# A straight terminal ray pays one odd toll per certified rank

The [local positive-integer countermodel](gilbreath-one-parity-switch-quadratic-mass-hostile-control.md) allows quadratic odd mass with few tolls when the ray can turn. There is a real restriction if the geometry is marked: **a straight final segment requires many odd tolls**, not merely many odd cells. This uses the actual [two-selector rank certificate at width P=8192](gilbreath-two-selector-8192-physical-collar-mass.md), available whenever the first-failure depth d is at least 134,482,470.

## The route tariff

Let s be the last wall 1 before a hypothetical first failure, and let h be its height. In the [terminal collar](https://github.com/eliottcassidy2000/abstract-structures/blob/cb665889ef48a52ff4f7cfe0b37ea9323e381e55/cards/marked-ray-escape/gilbreath-first-failure-terminal-collar.md), the marked rightmost parent at row s has height h+1. Follow a larger-parent route to it. Suppose its segment from row e to row s is straight, meaning all its backward choices are left or all right, with 0≤e<P. Put w=P−e and ε=h mod 2.

The segment pays at least **w odd sibling tolls**, except that the left-origin case e=0, P divides s, can lose ε from the bound. The final compulsory payment of 1 is separate. Thus if the entire route has total integer loss T, a final straight run starting at age e>0 has
`T ≥ P−e+1`.
For P=8192, with loss exactly three the final straight run cannot start before row **8190**. This is additional to any lower bound on the last odd toll: it restricts the last direction change, not just the date of a payment. It neither proves that a general route is straight nor excludes a late turn.

## Boundary tolls are Newton coefficients

Write c=d−s for the left column of the terminal base, n=s−e, and H=floor(n/P). The row-e interval in this collar has n+1 cells, indexed x=0,...,n from column c. A straight segment starts at one of these two extremes. Its sibling inputs are the boundary values of the *opposite* n-cell triangle, which excludes that starting extreme. Orient the sibling triangle so this boundary is its left wall (reflect indices if the origin was on the right). If z(y) is its top parity, y=0,...,n−1, its exact Newton expression is
`z(y)=Σ_(j=0)^(n−1) β_j binom(y,j) mod 2,`
where β_j is precisely the parity of that sibling toll at age e+j. If y=Pq+u, Lucas separates each pulse binom(y,j) into a product in q and u. Thus any aligned q-by-u measurement of the sibling top tape has rank at most the number of odd tolls. Reversing rows and columns preserves that rank.

## Getting an aligned physical rank witness, without buying a borrow

Use the corrected Newton polynomial of the wall, whose e-th difference D_e has degree at most n and agrees with the collar's physical row e except possibly at x=n, differing there by ε. For any chosen block start C in the physical column coordinate, consider w consecutive columns per block, with block q starting at C+Pq. The w-column matrix of D_e sampled at q=0,...,H−1 has rank w. Indeed any annihilating column combination is a high-index Newton polynomial of degree ≤H by Lucas (valid also at negative q). Vanishing on q=0,...,H−1 makes it a multiple of binom(q,H). The pure alternate selector annihilates it if H is odd, and the paired XOR selector if H is even. They read an anchored full-rank bank at the matching alignment modulo 2P. Taking the first w differences of order e is onto from each width-P raw row because w+e=P. Therefore no nonzero column combination can annihilate the H rows. The earlier s≥P² bound ensures a nonempty relevant block range.

If the straight origin is the **right** extreme, sibling coordinates are y=n−1−x. Write n=PH+t with 0≤t<P. Start the retained width-w blocks at x=t, then the sibling coordinate in block q is
`y=P(H−1−q)+(P−1−u),   0≤u<w.`
This is exact factorization, with no low-address borrow. All retained entries have x<n, so the rank witness uses actual parity rather than the corrected endpoint. Comparing to the Lucas rank upper bound gives at least w odd tolls.

If the origin is the **left** extreme, start at x=1; then y=x−1=Pq+u, with no borrow. Again the physical entries have x<n unless w=P and t=0. In that single endpoint case the width-P witness may use x=n; correcting one entry changes rank by at most ε. This proves the stated exception.

## Why this is a geometry condition rather than a general mass estimate

An arbitrary turning route interleaves two growing families of subintervals. The paid siblings do not form the wall of *one* opposite triangle, so its parity tape need not be a sparse set of Newton pulses. The low-toll countermodel and this rank tariff are compatible. A useful next step is to price how many rank directions a turn may introduce while retaining the actual route, instead of allowing an arbitrary change of interpolation frame at every row.
