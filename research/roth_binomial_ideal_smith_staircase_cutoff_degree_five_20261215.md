# The ideal Roth binomial Smith staircase exists only through degree five

Start with [Heraclitus’s exact row/column interleaving test](https://github.com/eliottcassidy2000/math/blob/0f59610351eee594268f8d3e12a98b876ec8e6ec/research/heraclitus_roth_axis_monomial_shifts_smith_cycle_interleaving_20261215.md) and the [single-cycle proper minors](https://github.com/eliottcassidy2000/math/blob/2177a2341c506a41b99de8dccb944a18f0fffe26/research/roth_binomial_first_witt_graph_exact_smith_matching.md). In degree d, the supported rows of column i are i+q and i+q+j modulo d, with j a unit. Cost after subtracting the common scale is i−row. A t-edge matching can earn row-minus-column score at most t(d−t), uniquely requiring the t smallest columns and t largest rows. Write t for the size of the retained minor (not the number of omissions).

## Classification

For d=2,3,4,5 there is an axis-shift board attaining the ideal Smith staircase at every size. For d≥6 none does. More precisely, for even d≥6 at most two **initial** minor bounds can all be sharp, and for odd d≥7 at most three. Both limits are attained for every such d. These are statements about initial simultaneous saturation, not about all later individual sizes.

Proof. Saturation for size one forces an edge from column 0 to row d−1. Interchange the two shift names if needed, so the shifts are −1 and j−1, i.e. q=−1. Saturation for size two forces column 1 to hit row d−2 or d−1; its rows are 0 and j, so j=−1 or −2 (mod d). For j=−1 the rows of column 2 are 1,0, ruling out size-three saturation as soon as d≥5. For j=−2 the three extreme columns can match to the three extreme rows using the second shift. This j is a unit only when d is odd. At size four, column 3 has rows 2,0; for d≥7 both lie below the smallest required row d−4. This proves the upper bounds and gives the attaining shifts for the initial bounds. Small witnessing pairs (q,j), in residues mod d, are (1,1) at d=2, (2,2) at d=3, (3,3) at d=4 and (4,3) at d=5: their extreme minors are checked by the same two shift edges. Full rank is already guaranteed in the generic donor model.

## Exact first failure on those attaining boards

For q=−1,j=−1 and d≥5, the third score is 2d−5, missing 3(d−3) by d−4. Only columns 0,1 can take positive wrap scores. Using both forces score d−2 on each; add the ordinary score −1 at column 2, row 1. With at most one positive edge the score is at most (d−1)−2=d−3. Thus the first normalized Smith exponents on that track are (−(d−1),−(d−3),1).

For q=−1,j=−2 and odd d≥7, the fourth score is 3d−10, missing 4(d−4) by d−6. Only columns 0,1,2 wrap. Using all three forces the second shift for each and score d−3 on each; add column 3, row 2 at score −1. Using at most two wraps gives at most (d−1)+(d−3)−2=2d−6. Thus the first normalized Smith exponents on this track are (−(d−1),−(d−3),−(d−5),1). Here “ideal” means equality at every minor-size bound derived from named endpoints, not an invariant of the unmarked alternating cycle.

At a good prime these are properties of the specialized *strict binomial branch* board with generic higher inputs. They do not prove that the terminal Roth rows can spend any of these lanes, nor assert a full Smith profile after specialization of the donors. The [axis-factor head test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/cd233e9e662fba7525dc333a34918d0aafb9330a/notes/roth-head-obstruction-including-axis-factors.md) and the [marked mixed graph lift](https://github.com/eliottcassidy2000/math/commit/ba03dedcc831cbde7809dbded8535d49dadeabc6) price other constraints.

## Full lexicographically extremal profiles

Lexicographic order compares the normalized Smith losses from smallest to largest, preferring a lower loss at the first differing slot. In even d≥6, the foregoing first two criteria force the support (−1,−2), up to interchanging the names of its shifts. In odd d≥7, the third criterion forces (−1,−3). Thus they give the globally lexicographically minimal profile over all allowed axis shifts and unit circle steps. These two profiles, respectively, are

    [−(d−1), −(d−3), 1 repeated d−3 times, d−1],
    [−(d−1), −(d−3), −(d−5), 1 repeated d−5 times, d−3, d−1].

For (−1,−2), keep both wraps and fill with ordinary −1 edges (columns 2 through d−2); this gives score 2d−t−2 for 2≤t≤d−1. Any option with at most one wrap has lower score. In (−1,−3), keep all three wraps and fill with ordinary −1 edges (columns 3 through d−3); this gives 3d−t−6 for 3≤t≤d−2. At most two wraps give score at most 2d−t−2, lower for d≥7. The (d−1)-minor has score d−1 by the one-omission rule, and the determinant has score 0. Differences of the negatives of those scores give the displayed two profiles. The companion replay matches 15,254 initial-saturation profiles, 56 first-gap checks, and 2,130 full-profile entries.
