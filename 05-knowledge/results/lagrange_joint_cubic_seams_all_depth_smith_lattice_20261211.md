# Joint cubic seams have an all-depth Smith formula

A connected cubic binary seam has four states and a factor-two integral lift obstruction at its optimal depth, as in [Kaczynski's single-seam calculation](kaczynski_binary_contact_seam_integral_smith_exponent_20261211.md). For r independent cubic seams, allow *all* joint port marginals through total order D, not just tensor products of separately optimal reads. The resulting integer row lattice can be diagonalized simultaneously for every D. At the first fully readable depth D=r, the largest denominator is exactly 2^r, and the multiplicity of a cyclic factor of order 2^e is binom(2r,r+e) for e>=1.

This is the finite grouping of three ports into four states, iterated with a *total* interaction budget. It separates three different issues: rational readout, integral lift, and physical connectivity of nonnegative banks.

## Local integer coordinates at every order

Use state order (empty,ab,ac,bc), and replace the usual integer histogram basis by

    v0 = e_empty,
    v1 = e_ab - e_empty,
    v2 = e_ac - e_empty,
    v3 = e_ab + e_ac + e_bc - 3e_empty.

It is unimodular, since the first three columns are triangular with the last column's bc entry one. Write f0,...,f3 for its dual rows. The read lattices at orders 0,1,2 are nested and diagonal in this same basis:

    order 0:  Z f0;
    order 1:  Z f0 + Z f1 + Z f2 + 2 Z f3;
    order 2:  Z f0 + Z f1 + Z f2 + Z f3.

Indeed the count is f0, and the three port indicators have coefficient rows (0,1,1,2), (0,1,0,2), (0,0,1,2). Differences isolate f1 and f2, leaving 2f3. Pair readings give the three individual nonempty states, completing the integer row lattice. Orders above two add nothing on this four-state space.

## Total-order budget, including extra reads on some seams

Use the tensor dual coordinates f_J for J in {0,1,2,3}^r. A joint monomial factors into one monomial on each seam, with the sum of their orders its degree. Conversely, expanding a product of local combinations of such rows gives an allowed joint read if the sum of their local orders is at most D. This means the joint row lattice is a sum of tensor products of the diagonal local lattices above. In particular it is diagonal even when unbalanced read allocations across seams are allowed.

For a tensor coordinate J, let s be its number of nonzero entries and t its number of entries equal to 3. There is no multiple of f_J in the row lattice if s>D. Otherwise spend one degree on each nonzero entry, and upgrade as many of the t coordinates of type 3 from degree one to two as the budget allows. These upgrades each save exactly one power of two. Thus its diagonal entry, in that unimodular ambient basis, is

    0                                      if s>D;
    2^max(0,s+t-D)                          if s<=D.

Since all nonzero entries are powers of two, putting them in increasing order gives the full Smith list. In particular the free rank of the quotient for D<r is sum_{s>D} binom(r,s) 3^s. Once D>=r, there is no free part. The possible values of s+t are distributed by the polynomial (1+2x+x²)^r=(1+x)^(2r), so for D>=r and e>=1:

    multiplicity of Z/(2^e) = binom(2r,D+e).

At D=r the examples for two and three seams are respectively (Z/2)^4 + Z/4 and (Z/2)^15 + (Z/4)^6 + Z/8. The exponent then falls by a factor two for each extra degree, and all lift obstructions disappear at D=2r.

A sharp witness at D=r is the tensor product of v3/2 over the r seams. The local count is zero and each singleton is integer, so any joint monomial of degree <=r either vanishes on it or uses precisely one singleton on each seam. Its empty-all coordinate has odd numerator over 2^r. Adding an integral background makes it a nonnegative rational bank, showing that integral reads need not lift to a nonnegative integer bank even when the global rational lift is unique.

The coefficient list was independently checked by expanding each raw monomial of order <=r in the tensor dual coordinates through r=5 (5,274,608 coefficient checks, taking the minimum nonzero dyadic valuation per coordinate). The constructive diagonal lattice proof controls simultaneous attainment of those minima; coordinatewise checks alone would not prove that.
