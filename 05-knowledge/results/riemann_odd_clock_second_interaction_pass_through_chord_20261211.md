# Passing through the first chord gives the next observed odd-clock return

The [all-width first-interaction proof](https://github.com/eliottcassidy2000/math/blob/7dc5db1369262c11c5b3dbce40ff2132001947c2/05-knowledge/results/kaczynski_odd_clock_complete_allwidth_first_interaction_proof_20261211.md) classifies the critical-root first returns through cost H=m−1 at every odd width. The next observed return uses the branch where one passes through the far endpoint of the first chord, which could not finish under the old budget.

For **every odd width m≥7** there is a first return of cost H+2 and length 2H+4. The witness has precisely three paid moves, of costs 3, H−4, 3. An exhaustive first-return census through cost H+8 at widths 13,15,…,33 found this to be the only return in that eight-layer interval. This is not yet an all-width exclusion of cost H+1, or an all-width uniqueness theorem at H+2.

## The exact witness

As in the first-interaction proof, work on the physical m-cycle with pointer at site 0 at the critical root. A preserves the matching, B pairs the pointer to the singleton and frees the pointer's old mate. At the root the singleton is 1, the wrap pair is (H,0), and the rest of the pairs are (2,3),(4,5),…,(H−2,H−1). Index moves from time 0. Use B at times

    0, 3, H+2, 2H+1,

and A at every other time before returning at time 2H+4.

1. The zero-cost B at 0 creates (0,1), freeing H. At time 3 the pointer's mate is 2. B joins 3 to H, frees 2, and costs 3. The physical chord is (3,H). There is no earlier root on the initial prefix.
2. The first time the pointer reaches H, take A on the chord, at cost H−4 (its mate 3 is in relative slot 4). This leaves the chord in place. The following A at site 0 is zero. At time H+2 (site 1) take B: singleton 2 is just ahead, so this costs zero. It creates (1,2) and frees 0. That move keeps the pointer from running into the singleton at site 2.
3. At time H+4 (site 3), take A on the same chord again. This time its mate H has relative slot H−3, costing 3. All other A's up to time 2H+1 are zero. At time 2H+1 (site H), the singleton 0 is immediately ahead, so B costs zero; it makes the wrap pair (H,0), repairs the chord and frees 3.
4. The pointer is now at 0, and all pairs are circularly adjacent. Two zero A's put it at 2 with singleton 3 immediately ahead, hence at the critical root. There could not have been a root while the chord was present.

The total bill is 3+(H−4)+3=H+2; the literal word, including its two passages through the chord before repair, is independent of any finite census. The width-7 witness exists too, but additional first returns already show up at nearby costs.

## Exact finite extension

Use nonnegative-cost breadth-by-length dynamic programming on canonical matching states, pruning a branch at its first return to the root and stopping when the entire frontier is empty. This is the same termination criterion as the [earlier width-35 census](https://github.com/eliottcassidy2000/math/blob/be82961fbd86303d8d6058c3d5882d24992c2c4a/05-knowledge/results/kaczynski_odd_clock_interaction_crossover_exact_width_35_20261211.md), with budget changed to H+8. No time cutoff is imposed. Reusing its two transition formulas, I tabulated the coefficients at costs strictly larger than H. The output for each m=13,15,…,33 was exactly [(m+1,2m+2,1)], in (cost,length,count) order. For m=11 there are also returns (18,27,1) and (18,36,1); for m=9, for example, there are seventeen returns at (15,23) as well as the explicit new witness. These small-width nonstable terms are a reason not to promote the finite exclusion to arbitrary width.
