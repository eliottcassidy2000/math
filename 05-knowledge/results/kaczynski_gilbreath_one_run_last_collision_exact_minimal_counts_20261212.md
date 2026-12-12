# Exact counts of the sparsest one-run last-zero collisions

[Euler's odd-width theorem](./euler_passcal_guarded_last_step_collision_support_exact_odd_widths_20261212.md) gives the minimum support for the last-pad collision and counts sparsest witnesses when the hidden Pascal difference has two or more runs. The remaining one-run case has an exact enumeration too. Write n=1+Lq with L=2^k, q=2^j−1≥3 and m=(q−1)/2. The number of unordered support-minimal pairs is

    2m       for L=4,
    6m²      for L=8,
    k m²     for L≥16.

For L=2 the alternating pair already balances, giving just one. These counts concern collisions at pad n−1 in the fixed Pascal-weight, guarded binary model.

## Only four kinds of common column matter

The one-run condition is exactly that q has all binary digits 1: in the [last-zero kernel formula](https://github.com/eliottcassidy2000/math/commit/4167103c6462e0e6b02858f9f021426865806779) the number of runs is the number of free high bits, so one occurs only if none are free. The hidden run is D={L(q−1)+1,...,Lq}. Take the first tape to alternate on D starting at its odd low slot. Its original Pascal read restricted to D is the single one at low position 1, as in Euler's proof. Outside D the two tapes use the same input sites. By the guard, site L(q−1) immediately before D cannot be occupied, and there are no sites beyond D.

An eligible exterior input has a unique high/low form La+b, with 0≤a≤q−2 and 0≤b<L. Its restriction to the Pascal rows in D follows directly from the Lucas submask test. The interior D rows have high word q−1 (all bits 1 except the lowest), while the final row has high word q and low word zero. Consequently the possible effects on the L bits of D are exactly:

| high a | low b | effect |
|---|---|---|
| even | 0 | all L slots |
| odd | 0 | E, just the final slot |
| even | b>0 | G_b, the interior low positions containing b as a submask |
| odd | b>0 | empty |

Each type E or G_b is available exactly m times. The weight of G_b is 2^(k−wt(b)); it includes the original first hit iff b=1. Equality of the two tapes' original Pascal weights requires exactly half of D to be lit after the common columns are applied, because the other tape's Pascal output is complementary on D and identical elsewhere. The common finite correction is counted only once: imposing the initial orientation fixes the ordering of the two tapes.

## Sparse repairs, completely classified

For L=4 one extra input is optimal. An effect of size one missing the original hit works; the only choices are E and G_3. An effect including the original hit would need size three, which is absent. This gives 2m.

For L≥8 exactly two extra inputs are optimal by Euler's minimum theorem. No pair containing an all-slot or empty effect is possible: balancing after an all-slot flip is equivalent to balancing without it, and no single input balances. Two final-slot effects cancel. The rest are as follows.

* **E with G_b.** If b=1, the combined size is L/2+1 and includes the first hit, so this works. Otherwise the required size is L/2−1, which would give 2^(k−wt(b))=L/2−2. This is possible only at L=8, with b=3,5,6.
* **Two G effects.** Write their sizes u,v and their intersection size t. Their symmetric difference has size u+v−2t. If it includes the first hit, exactly one input is G_1, so u=L/2, and one would need v−2t=1. Since v is a power of two and t≥1 this is impossible (odd v forces v=1). If it excludes the hit, require u+v−2t=L/2−1, an odd number. Exactly one size is 1, hence one input is G_(L−1), and its intersection with any other G is one. The other size must be L/2, so its b is a single-bit value other than 1: b∈{2,4,...,L/2}.

All enumerated choices satisfy the guard. An E and an even-high G_1 are separated by at least L−1 sites in the index difference; at L=8 the three extra G values are no closer than two to an odd-high zero. Two allowed G effects in the same even-high block are separated by L−1−b≥L/2−1; in different even-high blocks they are farther apart. The sites are all below the protected end of D. Thus each listed pair of effect types gives exactly m² distinct common supports. There are 1+(k−1) general pairs of types, and three extra at L=8.

The boundary case L=8 is a real arithmetic resonance: L/2−2 is itself a power of two only there. For width 25 this gives six minimal pairs; at width 49 (L=16,q=3) it gives four. A direct submask replay matched all formulas for L=4,8,16,32 and q=3,7,15. This does not assert anything about arbitrary prime-gap rows.

Archive routes: [the dyadic Gilbreath spike law](https://github.com/eliottcassidy2000/math/commit/6a482c39b309c7f118197b882b64cd1e687bc63c) motivates counting support types rather than only padded reports; [the closed Fibonacci parity tape](./kaczynski_zeckendorf_fibonacci_correlation_lucas_seams_20261212.md) distinguishes the last wrapped slot from ordinary interior sites; [the half-graph arbitrary-budget theorem](./kaczynski_halfgraph_exact_row_budget_and_total_rank_rigidity_20261212.md) is a separate example where the complete optimal repair pattern is stronger than an existence bound.
