# The exact defect and inverse count of a two-column affine shore board

This generalizes the finite two-column recurrence in [Euler's unequal-shore boundary](https://github.com/eliottcassidy2000/math/blob/d213fa931996a79930d81828118a647732b6a8a1/research/euler-gilbreath-unequal-shores-full-grid-and-five-site-defects.md). At zero defect the interval-tiling viewpoint is related to [de Bruijn's additive-system theorem](https://arxiv.org/abs/1301.6208); the defect calculation below is elementary and does not need that theorem.

## The minimum and the information it retains

Let the marked column separation, measured in units of the nonzero slope difference, be a positive integer d. Cover the N successive indices I=[0,N−1] by A and its translate A+d, choosing one marked column for every i in I. Count 2|A|−N as the defect. This is a two-column model, not a claim about arbitrary tensor decompositions. For an affine board with 2k−1 occupied cells and k old levels, all but at most one old level are used in both columns, so d is an integer after normalization. Every old level is used, and the single omitted cell can lie outside the interval or duplicate an index inside it.

Split the indices by residue modulo d. If one chain has L sites, an atom a in that residue covers at most two successive chain sites: a and a+d. Thus it needs at least ceil(L/2) atoms; consecutive pairs, with one boundary extension if L is odd, attain the bound. Write N=qd+r, 0≤r<d. There are r chains of length q+1 and d−r of length q, so the exact minimum defect is r for even q and d−r for odd q. Equivalently it is the distance from N to the nearest multiple of 2d.

The minimum has an exact marked inverse count. An even chain has a unique matching. An odd chain of length L has either one exterior endpoint (two choices) or one doubled interior index. In the latter case two adjacent pairs overlap at that index, so its position within the chain, zero-based, must be odd. Every odd index gives a unique pair placement from its two ends and two possible choices for the observed column at the overlap. Thus there are L+1 marked solutions on an odd chain and (L+3)/2 unmarked atom sets. The factors multiply across residue chains. This product is for a *fixed* normalized d, indexed window and ordered columns; it does not quotient by reflection, scale or choices of drift.

For N=2k−1 and k≥2, defect one is possible iff d divides k−1 or k. In fact there must be exactly one odd chain: N is one above an even multiple of d or one below. Counting the d=1 intersection only once, the total number of marked normalized defect-one boards across all d is
`2 sigma(k−1) + 2 tau(k−1) + 2 sigma(k) − 2k`,
where sigma sums divisors and tau counts them. This is a divisor/Ferrers factorization of the available one-cell repairs. A defect count alone records none of the placement or column choices.

## What absolute differences see

For d=1 and an interior overlap, write the normalized old tape as a_i=i−u_i, with u_i∈{0,1} the chosen column. The pairing alternates below the overlap and alternates in the opposite phase above it. Choosing a column at the overlap places the unique equal adjacent pair of u either immediately before or immediately after it. If that pair starts at t, |Δ²_signed u| is 2 everywhere except at t−1 and t where it is 1, dropping positions outside the second row. In detail, the absolute first row of u is binary, so D²u uses the adjacent XOR of its first-row bits, but the array here starts instead at the affine tape a_i: its increments are 1−(u_{i+1}−u_i)≥0. Its second absolute-difference row is precisely |Δ²_signed u|. Its literal third row is therefore zero away from the edges of the two-cell trough: at most two ones, at indices t−2 and t, clipped to the third-row interval. The two choices move this signal one site despite the same atom set, omitted-index tally and drift difference. Exterior cases have zero third row.

## Actual consecutive primes at seven sites

Two seven-prime windows realize the two column selections of the same normalized board A={0,1,3,5}, d=1, with the doubled index at 1. Use p_i=p_0+2(Mi−a_i).

- M=4, a=(0,1,1,3,3,5,5): 114743, 114749, 114757, 114761, 114769, 114773, 114781. Normalized third row: (1,0,0,0).
- M=7, a=(0,0,1,3,3,5,5): 3088307, 3088321, 3088333, 3088343, 3088357, 3088367, 3088381. Normalized third row: (0,1,0,0).

For each interval, trial division of every odd integer by odd divisors through its square root returns exactly the stated primes. These are third rows of the raw half-offset tapes; the corresponding unnormalized prime differences are twice these values. The two-shore fits have slopes M−1, namely 3 and 6 in half-offset units. These are two different prime blocks and do not give a fixed-drift collision.

For a separate finite compact check, enumerate A in [−d,N−1] and count marked covers by multiplying, over i, 1_A(i)+1_A(i−d). Taking the smallest |A| with nonzero count verifies both formulas for all 48 pairs 2≤N≤9, 1≤d≤6. In the zero-based subset encoding shift indices by d. At minimum a set element outside [−d,N−1] cannot be useful.

A necessary wheel test for any prime realization of the interior d=1 tape: each constant-column subsequence on either side of the equal pair is an arithmetic progression of step 4(M−c) for scale c, using p_i=p_0+2(Mi−c a_i). A run of L such sites above L forces every odd prime ≤L to divide this step, since otherwise the first p terms cover every residue mod p. This separates the geometric defect budget from actual prime adjacency. The result does not establish a leading-column statement.
