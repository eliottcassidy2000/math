# Equality with a common overlap fiber: fully occupied junction cells (pass 138)

Directory 000077: operational technology excluded; independent strengthening of [noncoprime shared-fiber threshold](https://github.com/eliottcassidy2000/math/commit/580701050a591feda460d0139e2c6686ac1215fa). At k>=3 reduced coprime axes d_i sharing order g, write L_i=floor(gd_i/2)+1, U=sum L_i−(k−1)g and T=U−epsilon (epsilon=2 if g even, 1 if g odd).

**Equality classification.** Normalize the common-block majority symbol to zero. Every first-failure observation is supported on a connected tree of one g*d_i line per reduced direction. Every junction is a FULL g-cell of nonzero marks, each line has L_i nonzero marks, and total weight is U. If g even, all nonzero symbols agree. If g odd, all lines of odd physical length are monochromatic on nonzero marks; the possibly even-length line may have one dissent. When g>1 odd such dissent must be private, not in a junction cell (the neighboring odd line is monochromatic and a junction contains g>=3 occupied sites). These conditions are sufficient.

To prove necessity, repeat the weighted ledger at t=T. Its initial upper bound is g+sum_remaining(L_i−g)+alpha−epsilon−gF, where alpha=(L_s−gs/2)+(L_r−gr/2), and F is the nonnegative cycle correction in previous proofs. Here alpha−epsilon is 0 or 1/2. Thus integrality, final component >=g, and gF>=1 whenever g>=2 and b>1 or u>1 force b=u=1. (For g=1 use the already established equality theorems.) Quotient guards hold at t=T as in pass136. Every inequality is now equality except possibly a half-unit in the initial two-axis computation. If the initial lines meet at a marked cell, the count of surviving nonzero intersection points must equal g; a one-point deficit would strictly lose one integer unit. During each later axis attachment K touched components can supply J<=gK black intersection points. Equality in the weighted ledger forces J=gK, consumes exactly L_i−J new points, and final component count1 with no unused additions. Thus all actual junction cells are full and all later selected lines have precisely L_i nonzero sites.

Write delta=wt(W)−T>0. Initial line occupancies k_s,k_r satisfy delta=2k_s−gs−eps_s=2k_r−gr−eps_r with eps_s+eps_r=2(alpha−epsilon) (0 or1). A connected collection of lines in distinct reduced directions has only one candidate positive line per direction: a different parallel line intersects at most one g-cell of their union, which contains <=g nonzero points and cannot be a positive majority. Hence for each fresh direction its saving is <=2L_i−g d_i. If g even, delta even and <=2, thus delta=2. If g odd and some fresh odd direction exists, delta<=1; otherwise k=3 and its only fresh direction is even, with s,r odd and delta odd<=2. So delta=epsilon and initial occupancies also L_s,L_r. All support claims follow. Savings <=2L_i−gd_i force the color restriction exactly: when physical length is even and delta=1, one dissent may occur, otherwise all nonzeros on that line must agree. Shared full cells propagate colors.

## Exact support enumeration
For one block write P=product d_i. For line vertex i of a junction hypertree, degree v_i satisfies 1<=v_i<=floor(L_i/g). Each junction uses a distinct quotient position, filling its g-cell. The support count for this abstract tree is

    P * product_i [ (d_i−1)_(v_i−1) * binom(g(d_i−v_i), L_i−g v_i) ],

where falling factorial (x)_j, because root placement and its first junction coordinate multiply to P, and every other new junction coordinate chooses a distinct available position along its line. Remaining physical marks (which can fill only part of a cell) are an arbitrary subset of the unassigned cells.

Define Q_i(z)=sum_{j=0}^{floor(L_i/g)-1} (d_i−1)_j binom(g(d_i−j−1),L_i−g(j+1)) z^j/j!. Then the total support count per block is

    P * sum_{m=1}^{k−1} (m−1)! S(k−1,m) [z^(m−1)] product_i Q_i(z).

This is exactly the bipartite tree coefficient of [pass131](https://github.com/eliottcassidy2000/math/commit/5dc3a1fa63d070311f066fbc0ef776be4eae3ed6) with line-degree weights. For g=1, Q_i=binom(d_i−1,h_i)*(1+z)^h_i and this recovers the earlier Prüfer law. For odd g>1 and one even reduced direction, multiply the individual tree weight by (a−1)[1+(a−2)(L_even−g v_even)] for colorings; otherwise factor a−1. Baseline/block choices remain independent.

Unlike g=1, internal translation of the g-cell can stabilize a support if the private subsets repeat under a fiber subgroup. Thus do NOT divide by physical length blindly. The polynomial counts labeled supports; quotienting by common-fiber symmetries is another layer.

## Atlas roots
- [Signed Ferrers opposite-pair partitions](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-opposite-pair-partitions-force-signed-ferrers-diagrams.md): retain exact occupied rectangles.
- [Convex support circulation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/convex-interval-tension-supporting-circulation.md): equality forces every named payment saturated.
- [Bott nonfree hole](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bott-free-pairwise-helly-and-first-nonfree-hole.md): one residual cannot disappear into a common-factor quotient.

Shannon's Moore pentagon exact tight-frame equality likewise distinguishes a single aggregate bound from the actual marked constraints all simultaneously tight. Here the saturated common cells supply a complete equality geometry in this discrete model.

## Worked reduced 3,5,7 example
At g=2 all four quotient junction shapes survive, with 144,824,400 labeled supports. At g=3 the 3-line cannot have degree2 (5 physical marks cannot fill two 3-cells), so three shapes remain, with 86,983,696,800 labeled supports. At g=4, 212,111,985,254,400. These are labeled, not cyclic orbit counts.
