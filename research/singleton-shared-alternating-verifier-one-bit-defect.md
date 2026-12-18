# Exact cost at every level for the shared alternating Fibonacci verifier

The [13-probe shared-chain example](https://github.com/eliottcassidy2000/math/blob/dd29ce0525cfdf75e412235a65939c3c403b6aab/research/singleton-verifier-shared-chain-consecutive-generators.md) has exact levels ⟨55,56⟩. Here the entire defect is determined for that construction, and for its version with n chain probes: cost is 2k when k∈⟨F_n,F_n+1⟩ (second generator F_n plus one), and **2k+1 at every other k**. The [two-copy DAG proof](https://github.com/eliottcassidy2000/math/blob/a970f15cbcbea818cccc71f635b256691b878274/research/singleton-multicover-logarithmic-arbitrary-semigroup-exact-cost.md) increments matching copies; the one-copy alternating board instead uses independently signed Fibonacci errors.

## A complete family of odd-cost covers

Let C be the chamber containing the last chain probe u_n and no balancing probe, and D the other chamber. Set the two added slack probes to zero. To build a cover of odd cost 2k+1, give C total k and D total k+1 after balancing. A complementary exchange is satisfied exactly when its two side weights are k and k+1 in either order. Therefore a chain probe in C may be set to its prescribed opposite-chamber parent subtotal *minus* a bit, and one in D may be set to its parent subtotal *plus* a bit. This follows by exchanging the containing-chamber probe with the opposite-chamber parent set; the +1 of the larger chamber is the available directional slack.

Ignore the balancing probe during the recurrence. Start u_1 at t, and let ε_i be its signed error at step i≥2, negative or zero in C and positive or zero in D. If P_i is the running subtotal of the chamber just updated and Q_i the other subtotal, then

    (P_1,Q_1) = (t,0),
    (P_i,Q_i) = (P_(i−1)+Q_(i−1)+ε_i, P_(i−1)),
    P_n = F_n t + Σ_(i=2)^n F_(n−i+1) ε_i.

Once P_n=k, the balancing probe has weight k+1−Q_n=Q_(n−1)+ε_n+1≥0. The new slack-equality exchange is valid because both slack weights vanish; the unpaired inequality adds the nonnegative seed weight to a chamber already weighing at least k.

## Reach every residue 0,…,F_n−1

When t=1 all indicated binary choices give nonnegative probe weights. Indeed every minus-bit step has opposite subtotal at least 1: the first opposite step sees t=1, and by the third step the seed chamber and its opposite are nonempty in total unless the opposite was itself a minus step with value zero. In that exceptional case only the seed chamber can next see zero, and it is the plus chamber; all later minus steps still see the original seed of weight one.

Signed subset sums of a consecutive initial list of Fibonacci weights fill an integer interval: reverse the chosen bit for each minus sign and subtract the total of the minus weights; the remaining unsigned subset sums fill an interval because each next weight is no larger than one plus the sum of its predecessors.

For n even and t=1, the minus weights at C steps sum to F_1+F_3+…+F_(n−1)=F_n, so the interval starts at zero and includes F_n. For n odd they sum to F_(n−1), so the t=1 interval starts at F_(n−2) and includes F_n. To fill the lower portion in the odd case, take t=0 and force the plus bit at i=2 to be one. The D chamber now has weight one before any C minus step, so all remaining choices are nonnegative. Their signed interval starts at F_(n−1)−F_(n−1)=0 and includes F_(n−1). These two intervals cover the full desired residue range.

For larger k add exact F_n-covers to a representative of its residue; cover weights and demands add. The previously proved exact-level condition then makes the odd-cost upper bound sharp at every gap. The construction was also replayed by enumerating both starting values and every error vector for n=3 through 15, covering all 1,594 named residue tests. This gives a finite budget formula, not just an eventual period, for the same 13-probe example and its entire one-copy family. It is not a theorem about fixed Rule 30 offsets.
