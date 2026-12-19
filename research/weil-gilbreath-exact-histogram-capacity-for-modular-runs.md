# Exact histogram capacity of modular runs in a difference row

For an arbitrary finite integer parent row, retain the multiset, but forget order. Fix two nested partitions of its values, called coarse and fine. An adjacent edge qualifies iff its two values are in the same coarse block and different fine blocks. For positive differences divisible by q, the coarse blocks are residues modulo q and the fine blocks are exact values. For an odd difference divisible by odd q, take residues modulo q and 2q. For odd differences alone use the one-block coarse partition and residues modulo 2. Several required divisibilities can be imposed together by replacing q by their lcm. If zero is allowed and only divisibility is required, it is enough to group by residue, and the simpler capacity is the full coarse-block size.

In a nonempty coarse block r write m_r for its mass and M_r for its largest fine-block mass. Set B_r=min(m_r,2(m_r−M_r)+1). For every L≥1 the **exact maximum number of starts of L consecutive qualifying edges**, over all reorderings of the row, is

    sum_r max(0,B_r−L).

The same reordering attains every one of these maxima simultaneously. In particular the best possible longest run has max_r B_r−1 edges. No probabilistic model or actual-prime rearrangement is assumed: the formula gives an upper bound for the original order from its own histogram.

## Proof

A maximal run lies in one coarse block. Among its b vertices, no two consecutive vertices belong to the largest fine block. Thus if it uses k vertices outside that fine block, b≤2k+1. Distinct maximal runs of edges have disjoint vertex sets (even when separated by a single bad edge). Suppose t≥1 such runs in r have b>L. The number of starts they contribute is at most m_r−tL and also at most 2(m_r−M_r)+t(1−L). These are at most m_r−L and 2(m_r−M_r)+1−L. Sum over r, counting zero when no run is long enough.

For equality, make each coarse block contiguous. If the largest fine block has more than half its vertices, alternate this fine block with every outside vertex, starting and ending in the largest block, up to B_r vertices, then append its unused copies. Otherwise a full no-repeat ordering exists. To see this, sort the fine blocks by nonincreasing mass, and write their copies in slots 1,3,5,…,2,4,6,… in that order. A block crossing the odd-to-even seam could contain adjacent positions only if its size is at least ceil(m_r/2). A block of that size cannot straddle the seam: the first such block fills the odd positions; any second, possible only in even size, fills the even positions. This produces one run of B_r−1 edges in every block, separated by bad edges. Singletons and an empty row contribute zero starts.

## The exact mark and what it misses

If a length-L positive q-divisible run is possible from a histogram, then some residue has at least L+1 entries and at least ceil(L/2) entries outside its most common exact value. This is a sharp minority budget, not a bound from the number of available colors. For example a board of t copies each of A and A+q admits 2t−1 such edges by alternating, or only one by grouping. Thus even exact one-cell marginals cannot distinguish short runs from very long runs when their capacity is large. In particular this does not prove a uniform asymptotic bound along consecutive primes. The failure is an order-loss analogue of [filtration sum ranks](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5a49559f2531f2e6a8e89ebb06c6efa9a1d504ca/research/heraclitus-sum-filtration-joint-rank-and-sharp-left-hull.md), and is weaker data than the [proper marginals obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/1c16615a6f2529b02cae760b62d89857e03c2893/abstract-concepts/filtration-sum-sharp-atom-invisible-to-all-proper-ranks.md). No descent statement is implicated.

Archive mechanisms kept separate: [fixed-count shuffle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-shuffle-midpoint-first-return-tiles.md) uses its law of order, whereas this bound allows adversarial order; [Catalan matching](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-fibre-edge-loss-perfect-matching-budget.md) charges whole edges, whereas this minority capacity charges both reusable incidences of an inside vertex, with one boundary vertex free; [binary seam erasure](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/absolute-difference-seam-direction-versus-binary-erasure.md) warns that replacing a fine class by residue can erase the positive-vs-zero split. The separate Fermat three-form sieve and #367 Pell lifts use CRT on simultaneous tests at one point; this row criterion also needs the joint residue class, but counts its vertices rather than independent orbit lifts.

## Exact checks

Exhausted all 292,965 pairs (word of length 1…7 over {0,2,3,6,7}, q in {2,3,5}); regrouping by multiset and taking actual maxima verified 11,487 multiset-q-length cases. Another 292,965 runs of the same census with coarse/fine moduli (1,2),(3,6),(2,6) verified another 11,487 cases.

For an actual-prime replay, start with consecutive odd primes 3 through 999983; take adjacent half-gaps, call that row depth 0, and iterate absolute differences. At each specified parent depth, partition from the left into disjoint 32-entry blocks, dropping the final incomplete block. Use q=7 and insist on positive differences. Columns are (parent depth, actual longest, largest histogram cap, blocks whose own histogram excludes 8 edges, blocks total):

    0     4    12    2119    2453
    7     2    14    2356    2452
    15    4    18    2395    2452
    31    1    15    2420    2452
    63    1    10    2449    2451
    127   0     0    2449    2449

These are within-block bounds and say nothing about runs crossing chosen block boundaries. At depth 63 there are still two blocks whose histograms allow 8, even though the actual longest within any block is 1. Order information remains necessary even in this deep finite sample.

Replay pseudocode: construct primes by Eratosthenes; for each full block group exact values by residue and compute m,M,B; scan the edges and reset a run whenever its absolute difference is zero or not divisible by 7. Advance depth by replacing the entire current row by adjacent absolute differences before making blocks again.
