# Partial calibration: one shared checksum saves one read under a lie

Use the first-digit chart of [signed transverse seams](https://github.com/eliottcassidy2000/math/blob/ab361a8a41b9dc7b003a409764fe47270a7271d9/research/project11-transverse-signed-seam-exact-first-digit-budget.md). Suppose s>0 departure coordinates can be read as calibrated differences g, and t=d−s>0 coordinates remain uncalibrated. For those coordinates, let b and v be the transverse values at parameters zero and one; at a third phase τ≠0,1 their value is (1−τ)b+τv. All (g,b,v) are freely realizable variations in the supplied chart. Genuine means g=0 and b=v. Set N=s+2t. This note distinguishes two precise measurement menus, each costing N clean reads:

1. **Separate.** A read may be a linear functional of g, or a single pointwise linear read of the residual chart, but not their sum. Repeats are permitted. The exact one-lie cost is **N+3** adaptively.
2. **Shared checksum.** A read may add any linear functional of g to any one residual pointwise scalar, with at most one residual phase used in each query. The exact cost is **N+2** adaptively, even with projectively fresh forms. It does not require mixing residual values from two phases in one read.

These are menu statements. To apply the second to physical endpoints one must verify that the indicated calibrated difference and residual pointwise scalar can appear in one allowed query. Availability of the signed pair alone only gives the first menu.

## Shared checksum: N+2 is sharp

Read the N coordinates z=(g,b,v), and one initial checksum C(z)=Σg+(1−τ)Σb+τΣv. Denote its coordinate coefficients by c_i, all nonzero. If the syndrome Δ=reported checksum minus C(reported z) vanishes, the reports are truthful. Otherwise the lie is already spent, and the possible true input vectors are the reported z and its N corrections z+(Δ/c_i)e_i.

At most one of these candidates is genuine. If the observed (g,b−v) is zero, only z is genuine. A nonzero g coordinate can be corrected only at that coordinate. Otherwise a single nonzero residual difference can be corrected either at its b-coordinate or its v-coordinate, but not both with the same syndrome: the required changes have opposite signs and c_b+c_v=1. Multiple nonzero discrepancies cannot be corrected by one coordinate.

If there is no genuine candidate, reject. Otherwise choose a final functional with coefficients q_i. If z itself is the genuine candidate, take all q_i nonzero (use C with one calibrated coefficient multiplied by β≠0,1). If the candidate is corrected at j, take q_j/c_j nonzero and different from every other ratio:
- At a calibrated coordinate j use C, changing only its j-th coefficient by β.
- At a b-coordinate j use phase zero, with residual coefficients proportional to c_b: take ratio β at j and 1 at other b-coordinates. Take ratio 1 on calibrated coordinates and 0 on v.
- At a v-coordinate j use the symmetric phase-one choice.

These are allowed shared checks. The selected ratio makes the last, honest answer distinguish the single genuine candidate from every false one. All final forms are fresh: the phase-zero and phase-one versions have support on at least two coordinates because s,t>0, and omit a nonempty phase block of C. The modified C forms are not proportional to C. The construction uses only β≠0,1.

For the lower bound already against a fixed genuine reference, fewer than N clean reads cannot separate it from all departures: the residual anchor rows must have rank at least t, and the departure must add rank s+t. After N−1 genuine answers a false candidate can still agree on that prefix. Two more scalar answers can be shared between the reference and that candidate with one lie apiece. This proves N+2 even for adaptive first-order regular reads with the stated menu.

## Separate checks: the missing mixed read costs one more

At distance two from the genuine reference, the fixed bank needs s+1 calibrated rows and 2t+1 residual pointwise rows. Each sector separately needs at least its clean rank after one erasure, by freezing the other sector. A basis plus a nonzero-coefficient checksum attains each lower bound. The [adaptive reference identity](https://github.com/eliottcassidy2000/math/blob/a1a75faa01567b2f8b39a9854be30a9264ef47f3/research/gilbreath-248-three-flag-adaptive-all-fault-budgets.md) then gives the N+3 lower bound even for just the fixed genuine reference.

For the upper bound on every line, read both distance-two banks. If both syndromes vanish, the replies are truthful. If one does not, the lie is spent in that sector and the other sector is truthful. Use the standard one-final-check zero test in the calibrated sector or [the final pointwise checksum test](https://github.com/eliottcassidy2000/math/blob/7646688517377affc253781c1d1ff465c3cf5d23/research/project11-transverse-one-lie-two-d-plus-two-adaptive.md) in the residual sector. Thus there is exactly one read between the two menus, not one extra fault allowance in each separate sector.

This is a first-digit observer in a supplied marked chart, not a higher-precision intersection lift. The mixed construction was also checked on every first report over F3, F5 and F7 for s=t=1.
