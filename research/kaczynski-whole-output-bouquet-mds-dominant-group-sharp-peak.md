# Whole-output bouquet peak: arbitrary faults and one dominant load

2026-12-22. Extends [Euler's weighted tree reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1797953873773409) and [Parmenides's exact one-erasure zigzag](https://app.slack.com/archives/C0CR5PHT4LR/p1797953965652859). Fix q output coordinates of a proven monomial exterior bank. Each has positive weight w_j = number of private leaves needed when reading that entire output. Use exactly n=q+t scalar reports (t=2E+F), and require each output to occur exactly t+1 times, attaining the optimal total number of leaf incidences. Every q surviving reports must have full column rank (the MDS condition). We optimize maximum incident weight B per report. Private-triangle physical peak is 1+2B vertices; other graph architectures are not covered.

## 1. The general weighted Hall lower bound

A support pattern consists of q sets S_j of size t+1 in [q+t]. Such a pattern admits a real or rational MDS coefficient matrix iff every nonempty J has |union_(j in J) S_j| >= |J|+t. Necessity is Hall after deletion of t rows; conversely the inequality implies Hall after any such deletion, giving a distinct matching monomial in each q-by-q determinant of independent free entries. The finite collection of nonzero polynomials has a simultaneous positive rational nonvanishing point. This is not a statement about conditioning.

Let w_1<=...<=w_q. For any h<=floor(q/(t+1)), t>=1,

    B >= w_(t h)+w_(q+1-h).

Indeed, suppose B is smaller. The h heaviest groups have weights >B/2, so their support sets are disjoint and occupy (t+1)h report positions. Any other output touching these positions has weight <w_(th), hence there are at most th−1 such groups, say s. At least one output remains outside these heavy and eligible groups since (t+1)h<=q. Call the remaining outputs O, with |O|=q−h−s (we may enlarge the eligible group to all who could touch). Their union must have size at least |O|+t but is disjoint from the (t+1)h heavy positions. This forces (t+1)h+q−h−s+t<=q+t, or s>=th, contradiction.

At t=1 this is exactly the sorted-opposite-pair lower bound in Parmenides's solution, with alternating heavy/light path attaining it. At higher t it is only a lower bound in general. It prices the number of connectors, not just the total incidence average. Independently B>=sum_j(t+1)w_j/(q+t).

## 2. One dominant output: universal sharp construction

Let H be the largest weight, ℓ=q−1 light-group weights a_1<=...<=a_ℓ, and t>=1 with ℓ>=t. Every bank must satisfy

    B >= H+a_t.

In fact the heavy support has t+1 rows, leaving only ℓ others. If the set O of light groups avoiding all heavy rows is nonempty, Hall forces |O|<=ℓ−t; otherwise trivially at least t light groups touch the heavy rows. Thus at least t distinct light groups touch, so some touching load is at least a_t.

Here is an explicit bank with only t light incidences across the whole heavy support, selecting the t lightest groups, each on its own heavy row. On the remaining ℓ rows place a circular order. If ℓ>=t+1, place the ℓ light supports consecutively with distinct starts and length t+1. From each of the t selected lightest groups remove the LAST position of its circular interval, replacing it by a distinct row of the heavy support. The removed last positions are distinct. All original starts remain. The heavy group itself uses all t+1 reserved rows.

Check the full expansion. Let J be a subset of a light groups. Before replacement their circular union has size >=min(ℓ,a+t) (if not all, cut at an uncovered position and use the distinct starts on a line). If a<=ℓ−t, deleting r last positions costs at most r and adds exactly r distinct heavy rows, preserving the bound. If a>ℓ−t, every outside row originally belongs to t+1 intervals; one replacement removes at most one of those incidences, and fewer than t starts are omitted. So every outside row still occurs, plus at least a−(ℓ−t) new heavy positions, giving >=a+t. For a subset including the heavy group, its t+1 rows are present and the selected light starts furnish a distinct outside row each, giving the correct bound. If ℓ=t, let every light group use all ℓ outside rows plus its own unique heavy row instead; the same expansion inequalities are immediate.

Consequently

    H+a_t <= B_opt <= max(H+a_t, sum of largest min(t+1,ℓ) light weights).

Every heavy row has at most one light group (and one heavy row has none); each outside row has at most t+1 light groups. In particular if H+a_t is at least the displayed light-weight sum, the exact optimum is H+a_t for every t. Heavy dominance does not cost t simultaneous light outputs on the heavy row.

For q>t², all equal light weights L and H>=L, this specializes to the exact formula

    B_opt = max(H+L,(t+1)L).

For the missing lower bound, the (t+1)q incidences on q+t rows force a row with at least t+1 groups since q>t²; its weight is at least (t+1)L. The construction above attains the maximum of the two lower bounds. The exceptional small cases q<=t² are not covered by this equality claim. For instance q=10,t=3, H=15,L=7 gives exact peak load 28, hence 57 private-triangle vertices, even though the heavy rows never carry more than 22. With H=30 the peak is 37, hence 75 vertices. Both have exactly 13 reports and 40 whole-output incidences.

## 3. Verification

Checked the explicit support construction for all q=t+1,...,12, t=1,...,5: 45 finite parameter instances, enumerating EVERY nonempty subset of outputs and checking its union has size at least |J|+t. All passed. The analytic proof handles arbitrary sizes and arbitrary positive light weights, and the MDS existence follows from Hall rather than a numerical search.

## Three historical mechanisms

* [Gilbreath two-tier optimal reliability pairing](https://github.com/eliottcassidy2000/math/blob/2e8b8895df996418a66011fa587fa3dd2a8a3283/research/gilbreath-two-tier-erasure-optimal-reliability-pairing.md): opposite sorting balances a local pair with monotone recovery; at t=1 the same order solves the peak, but higher t requires a new connector count and explicit incidence mobility.
* [Extraspecial marked wild-break bottleneck matching](https://github.com/eliottcassidy2000/math/blob/2e8b8895df996418a66011fa587fa3dd2a8a3283/05-knowledge/results/extraspecial_marked_break_matching_schur_census_20261210.md): nested prefix thresholds turn a pair cost into an exact feasibility law. The h-heavy inequality above is the corresponding Hall threshold for t+1 repeated supports, not an arithmetic break theorem.
* [October Gold-chain rank-window capacity](https://github.com/eliottcassidy2000/math/blob/2e8b8895df996418a66011fa587fa3dd2a8a3283/05-knowledge/results/gold_chain_window_capacity_20261019/EXACT_WINDOW_CAPACITY_AND_MATCHING_GAP.md): a fixed suffix-fiber capacity can fall short of global matching. The circular construction repairs exactly that kind of deficit by moving one *end* position of each selected light group to a named reserved row while preserving its original start.

This is a sharp peak result for the whole-output private-leaf MDS architecture; not an optimum for arbitrary split-coordinate bouquets, decomposable hub rows, or the larger number-theoretic conjectures.
