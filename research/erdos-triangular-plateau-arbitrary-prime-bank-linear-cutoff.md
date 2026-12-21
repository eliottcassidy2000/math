# The largest plateau clock controls all long windows, with a linear cutoff

**PROVED.** Let P be the largest of k distinct prime periods, each at least 5. In each period take two adjacent ones at unknown phase, and XOR the k tapes. Consider the Hamming distance between distinct permitted inputs on consecutive windows. The slots can either all be active or independently optional. For every integer
    n ≥ max(P, ceil((7P/6)·(9^k−1)/2)),
the exact minimum distance at n=qP+r, 0≤r<P, is
    all active: 2q + 1_(r≥P−2);
    optional:   2q + 1_(r≥P−1).
This extends the [exact 5/7/11 all-window result](https://github.com/eliottcassidy2000/math/blob/d56eb427e406f9ccc7a4df34d5daf9f0beb1150e/research/fermat-triangular-plateau-all-prefix-distance-and-mixed-fault-budget.md). The new threshold is conservative, but linear in the largest period for each fixed bank size; it does not need a scan of the common period. It prices errors on a supplied plateau tape, not the computation of that tape or a finite-table halting reduction.

## Separate a sparse single clock from all other differences

Subtract two inputs slot by slot. Each nonzero difference has weight 2 or 4 on its own period. A weight-two difference between active phases is exactly two ones with cyclic gaps 2,p−2. In the optional model the wider gap p−1 is attainable using an adjacent pair against the absent slot. Minimizing over phase gives the displayed formulas for a single weight-two slot, and those minima are nonincreasing with the slot period for every n: the first residual one appears at length p−2 or p−1, and the second at p, and the following thresholds repeat every p. Thus no smaller period of this type can lower the displayed benchmark, and the largest clock attains it. The benchmark is at most 2n/P.

For all other difference patterns, the full-period density is
    ρ = [1−∏(1−2w_p/p)]/2,
where w_p is the component weight; this follows by the CRT. A single weight-four slot has density at least 4/P. If there are at least two active differences and all factors are nonnegative, their product is at most (1−4/P)², giving
    ρ−2/P ≥ (2/P)(1−4/P) ≥ 6/(7P),
where P≥7 whenever there are two distinct slots. An odd number of negative factors instead gives ρ≥1/2. Two negative factors are possible only for weight four at periods 5 and 7; their product is at most 3/35 and hence ρ≥16/35. Both bounds also give excess at least 6/(7P). This covers every pattern not already handled by the single weight-two calculation.

## A discrepancy bound without enumerating the common period

Write f_p(t) for the binary difference at a slot, now as an integer. The XOR is the integer expansion
    Σ_(nonempty S) (−2)^(|S|−1) ∏_(p∈S) f_p(t).
By the CRT, an intersection indexed by S is supported on exactly ∏_(p∈S) w_p classes modulo the product of the corresponding periods. In any consecutive window its count differs from n times its density by at most that many classes, since each class count errs by less than one. Summing the absolute errors and using w_p≤4 gives
    |window weight − nρ| ≤ (∏_p(1+2w_p)−1)/2 ≤ (9^k−1)/2.
Any nonsparse difference therefore has at least 2n/P ones once n passes the stated bound. Combining it with the exact sparse benchmark proves the law. If the known bank is small, the same proof may use the actual support of each difference and its own weights and density, rather than the uniform 9^k bound.

For sufficiently large error budgets, the resulting exact inversion is also explicit: with e erroneous bits and no marked erasures, the first adequate window has length P e+P−2 in the active case and P e+P−1 in the optional case. This assertion is for e large enough that this window and the preceding one are past the cutoff. Bounded windows can still exploit cancellations between the clocks; the 5/7/11 replay shows why the tail statement cannot simply be extrapolated down to short windows.
