# Gilbreath at depth 63: quarter counts close the order gap for eight-edge runs

This extends [Weil's histogram capacity calculation](https://github.com/eliottcassidy2000/math/blob/bc7714025b567a1b2b2f9d637bc863a1b6a2d6b9/research/weil-gilbreath-exact-histogram-capacity-for-modular-runs.md). The edge predicate is a *positive* difference divisible by 7. For a coarse residue containing exactly two heights A,B, a candidate interval of L qualifying edges requires exactly one of two alternating words of length L+1. Partition the window into subblocks and retain its histogram on each subblock. A prescribed alternating placement is possible under reorderings within subblocks if and only if its required A and B counts fit in each subblock. Necessity is immediate. Sufficiency follows by placing the prescribed symbols then permuting the unassigned remainder within each subblock.

## Actual-prime replay with no gap at block seams

Use all consecutive odd primes through 999983. Starting at adjacent half gaps (depth 0), take absolute differences 63 times, leaving 78433 entries. Take 32-entry windows at zero-based indices j divisible by 16, truncating the last window and dropping windows shorter than nine. These 4902 windows cover every possible length-nine interval. The first histogram test, min(m,2(m−M)+1)≥9, leaves five windows, each with exactly one candidate residue and two heights. The prefixes p_j of the corresponding input cones, height pair, first/second half multiplicities and number of oriented length-nine placements after checking both halves are:

    369997   (1,15)  (3,0) (3,4)  0
    370193   (1,15)  (3,4) (9,0)  0
    620777   (0,7)   (8,3) (4,1)  2
    840331   (0,7)   (9,0) (2,5)  0
    840601   (0,7)   (2,5) (3,0)  0

For the remaining window, its four successive eight-entry quarters have counts (5,0),(3,3),(1,1),(3,0). The only half-eligible starts are at offsets 9 and 10, beginning with 0. Starting at 9 requires four zeros in the second quarter, where there are three. Starting at 10 requires two sevens in the third quarter, where there is one. Thus *every* length-eight positive 7-divisibility run is excluded by the quarter counts throughout this finite row, including the old block seams. A direct global ordered replay independently gives actual maximum one.

## Uniform reordering benchmark, not a prime probability

In a window of n entries with A,B counts a,b, let T_l be the expected number of starts of l alternating edges over uniformly permuted entries. For u=ceil((l+1)/2), v=floor((l+1)/2), and falling factorial notation, T_l=(n−l)((a)_u(b)_v+(b)_u(a)_v)/(n)_(l+1). By decomposing into maximal alternating runs, the number of maximal runs of length at least L equals the number of L-starts minus the number of (L+1)-starts, exactly. If min(a,b)<2 floor((L+1)/2), two such maximal runs cannot coexist, so the event probability is exactly T_L−T_(L+1).

For Weil's two original disjoint 32-entry exceptions (a,b)=(6,4) and (11,5), this gives exact reordering probabilities of 1/24542700 and 979/58902480 at L=8. An independent integer dynamic program agreed: keeping remaining A/B/outside counts and current alternating suffix (last color and length), count words avoiding suffix length nine by summing over each available next color. This comparison is purely a histogram shuffle, not a probabilistic model for actual prime gaps. All exclusions above concern one specified finite range, depth and modulus. The useful transferable order check is whether a uniformly small number of interval cuts leaves few or no suspects at larger depths or for other q; no uniform prime theorem is inferred.
