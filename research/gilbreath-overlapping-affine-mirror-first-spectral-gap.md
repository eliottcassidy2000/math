# The first spectral gap in the overlapping affine Pascal bank

[Riemann's all-rank compression](https://github.com/eliottcassidy2000/math/blob/0799b53eb9f2b2a4d2e346cf4f7cf5bc785be397/research/gilbreath-affine-mirror-three-kernel-dimension-overlapping-circuits.md) gives the minimum when the affine kernel has dimension three, contains the full-one vector, and has all four address cells nonempty. Its equality case and its first gap can also be determined. This is a fixed binary-strip result; it makes no assumption about the mask of a prime tail.

Write d for the codimension and hence d+3 for the total size of the four nonempty active cells. For a cell containing s zeroes and t ones in the marked solution, write B=2^s+2^t−2 and D=2^s−2^t. The report cost is

    C = (∏ B_i + ∏ D_i)/2 + Σ_i ∏_(j≠i) B_j.

A *profile* fixes the sizes and the unordered pair of symbol counts in each cell. Its best cost uses the negative sign of ∏D_i when nonzero. If every cell is monochromatic that sign excludes the zero target; with a mixed cell the target is nonzero independently of the sign.

Put q=2^floor(d/2). For d≥6 the unique minimizing profile, up to cell order, is three singletons and a balanced long cell of size d. Its cost is T_d=7q−6 for even d and T_d=10q−6 for odd d. The next possible **profile optimum** is
    
    T_d + q       (d even),
    T_d + 2q−4    (d odd, d≥7).

Allowing all marked solutions, rather than choosing the best sign for each profile, the first gap above T_d is exactly q in either parity. At odd d the balanced long cell already has |D|=q, so changing the product sign in the minimizing profile adds q. At even d that product is zero and its sign cannot buy an intermediate value.

## Proof of the optimized gap

Start with d=6 and d=7: direct substitution over sorted positive cell sizes summing to d+3, and minority counts 0≤t_i≤floor(n_i/2), gives the unique best profiles and the first two values (50,58) and (74,86). The enumerator in the linked note computes these by keeping the two smallest distinct costs instead of one.

Induct from d−2, starting at d≥8. If some mixed cell of size at least three is available, remove one zero and one one there. As in the original compression, the shortened best profile is valid and the old cost minus twice its cost is 2J, where J is the sum of pairwise products of the three other B_i. Since B_i≥1, J≥3, with equality iff the three others are singletons.

* If the shortened profile is not optimal, the new gap is at least twice its old gap plus 2J−6. At even d that is at least q. At odd d the doubled gap is 2q−8. If the other cells are not all singletons, J≥5, giving the extra four needed. If the other cells are singletons, the only nonminimal long-cell split begins one bit farther from balance, and direct substitution gives gap 4q at odd d (q at even d).
* If the shortened profile is optimal, growing its long cell in the balanced-pair direction merely gives the new optimum. Growing a singleton instead makes a mixed cell of size three, retaining a balanced cell of size d−2. Its cost is 11q−18 at even d and 16q−18 at odd d, both above the claimed second value.
* If there is no mixed cell of size at least three but some mixed size-two cell, ∏D already vanishes. There is also a monochromatic long cell at this rank. Switching one of its symbols strictly decreases B, without changing the zero D product. The resulting profile has a mixed long cell and cannot be optimal because it still retains the separate size-two cell. Apply the preceding cases to that lower cost.
* If all cells are monochromatic, the triple-product terms alone give C≥4·2^(3(d−1)/4), as in the original compression. This exceeds the proposed second value for d≥8 (also for d=7).

The even profile bound is attained by moving one bit away from balance in the long cell of (1,1,1,d). The odd bound is attained by the balanced split in each cell of (1,1,2,d−1). These substitutions also establish existence of the stated second values, not just exclusions.

## A complementary concentration rule

The argument above reshapes a profile by deletion. There is another exact reduction when the four within-cell imbalances |s−t| are held fixed. Let U_i=B_i+2. Moving one zero-and-one pair from cell i to cell j multiplies U_i,D_i by 1/2 and U_j,D_j by 2. This preserves the two products U_i U_j and D_i D_j. With the other two cells k,l fixed, the entire variable part of C is then

    −2(B_k+B_l)(U_i+U_j).

Consequently over a fixed budget of paired bits the cost is strictly concave along each two-cell transfer. A minimizing profile at fixed imbalances has **all surplus pairs in one cell**, where a zero-imbalance cell must keep one pair to stay nonempty. Thus that fixed-imbalance optimization needs at most four tests, not an enumeration of every composition. This is a different compression from removing bits altogether.

Archival comparisons: [marked lattice](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) retains the coordinate label needed by a deletion; [clock versus cokernel](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc) distinguishes equal unsigned marginals from a marked phase; [fixed-short ledger](https://github.com/eliottcassidy2000/math/blob/d04e2df7303383763f10870c42d265967b770203/05-knowledge/results/chanpak_vitali_short_fiber_capacity_20261209.md) suggests separating an optimized profile from the individual witnesses inside it. Here that last distinction is exactly what changes the odd-rank runner-up.
