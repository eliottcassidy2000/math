# COMPLETE characteristic-23 marginal support law, with a new all-union cut filter

Ordered session 177/223; pinned crypto-notes manifest directory 000136 (manifest only). Independent exact modular incidence proof extending 134–135.

**Theorem:** in every characteristic23 field, the unsigned top-marginal minimum is 2^k through k69, uniquely alternating k-pair cube; from k70 onward it is C(k+22,22), uniquely constant complete block on k+22 sites. Transition C(92,22)=923,832,808,668,641,263,860 <2^70. All proof comparisons in the finite ladder use arbitrary-size integers, not floating rounding.

## New all-union cut pruning
For a symmetry partition of a complement kernel f, let C be ANY union of its transposition-equivalence classes, size c. Every transposition between C and its complement gives a nonzero swap difference, costing at least L. Thus there must be at least c(v-c)L named swap incidences across the support. A d-set selecting x in C supplies at most
J_C(x)=x(v-c-d+x)+(c-x)(d-x)
such incidences, and there are C(c,x) C(v-c,d-x) such sets in the whole slice. Greedily take at most W of these sets in decreasing J_C. If the sum is below c(v-c)L, this union size c is forbidden. Unlike the individual-class filter of 132, do NOT prune on the orbit C(c,x) here: a union of several classes need not be invariant under permutations between them. This weaker but general cut test is valid on every union. While generating partitions, maintain the set of all partial union sizes and reject a new class if any resulting union size is forbidden. This supplements the original individual-class filter, min-class bound and global D cap.

Exactly two-class partitions require no computation at all: their min/equality classified analytically in 135. Thus enumerate only partitions with >=3 classes. Apply the full exact global profile knapsack (127); if any survives, its compressed up-sum matrix would need examination.

## Complete finite ladder and transition
For k24..69, d23..k-1, L=C(k+21,22) from preceding complement rung and W=C(k+22,22)-1. Complement d<22 zero, d22 constant, by the general swap lemma. Nonconstant f must pass the all-union filter; constants when allowed have full support >W. Across the entire exact ladder, 2,766 partitions with >=3 classes pass the coarse individual/all-union conditions. ZERO survive full orbit-weighted incidence knapsack. Thus every indicated kernel has minimum >=C(k+22,22), attained by the fixed (d-22)-subset indicator. Two-class cases are already covered by the analytic theorem, so there is not one modular coefficient-kernel search in this whole new prime ladder.

For k<=22 usual cube; at k23 smaller complement d22 clique too costly. For k24..69 link induction forces v<=2k at support<=2^k, and every smaller v excluded by the above lower bounds, since C(k+22,22)>2^k. Equality uses the unique minimum-link cubes to force the paired skeleton.

At k70, previous minimum2^69 and W=C92,22 force active v<=109. For all candidate d23..39 use L=C91,22 and W inclusive; again ZERO partitions with >=3 classes pass even the full needed capacity test. All two-class equality cases by 135 have every complement containing a fixed (d-22)-set, so their actual original active sites number92, not v>92. At d22 constant kernel gives exactly the claimed complete family. For subsequent k, active v>=k+22 and link counting propagates the bound uniquely. Arbitrary extension fields included via finite F23-linear projection preserving nonzero support.

Reproduction: Pascal integer binomials with all weights/histogram populations saturated at W+1; for each v,d compute forbidden individual and union sizes from sorted J_C capacities; enumerate descending partitions while updating all subset sums of class sizes; retain >=3 classes, global D cap and min size; run grouped orbit profile knapsack exactly as in 129/133. The total count2766 excludes them all. At the transition the profile search d23..39 reports no >=3 candidates. No claim is made that this all-union filter universally suffices for every prime.

Three roots: old 23/89 Golay numeric and marked port themes, the Fermat/Platonic characteristic cube-complete dichotomy, and Moore sunflower all-shore versus pairwise incidence constraints. The new all-union veto is a concrete amplification of named geometry. This completes p23, not the all-prime conjecture yet.
