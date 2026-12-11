# Two spectator chains refute additive threshold flop distance under interleaving

2026-12-11. [Hadamard's packet construction](hadamard_threshold_independent_flop_detours_20261211.md) adds local legal distances for contiguous blocks, and correctly adds ordinary inversion costs for reversing blocks. The corresponding claim for arbitrary interleavings fails even with one four-flop packet and two independent single flops. In fact the extra cross cost is unbounded even though there is only one nontrivial packet.

Keep the same A,B,C,D square, with forbidden local first pairs AD and BC (in either order). Let E=E_1...E_m and F=F_1...F_n be ordered spectator chains for m,n≥1: each mark is an independent singleton, so no spectator changes prefix feasibility. Compare the legal words

    X = A E B D F C,          Y = D F C A E B.

Let K=2m+2n+mn. The ordinary inversion distance is 4+K; the exact legal adjacent-swap distance is

    6 + K + 2 min(m,n).

Here K counts the pairs that must swap and involve at least one spectator: D and C cross each E, A and B cross each F, and all E/F pairs cross. In particular m=n=1 gives distance 13, not the nominal 6+5=11 from the sum of the local legal distance and the cross inversion cost.

## Why arbitrary shuffling cannot lift a local shortest path for free

In projection to the square, every route begins at ABDC and ends at DCAB, hence uses at least six internal swaps. Before its *first* internal swap only AB, BD, or DC are adjacent in this projection. The middle swap BD is illegal because its resulting prefix is AD. To swap AB every E_i must leave the interval between them; for each E_i some relative order against A or B is overturned before that swap. Neither relative order is inverted at the final endpoint, so each such pair pays at least two swaps invisible to the endpoint inversion cost. Swapping DC instead costs the same argument with the n spectators F_j. This proves the lower bound without assuming anything about later internal or spectator moves.

The following path for single E,F has the six internal swaps, exactly the K=5 required cross swaps, and exactly two extra A/E swaps:

    AEBDFC EABDFC EBADFC EBDAFC EDBAFC DEBAFC DEBFAC
    DEFBAC DFEBAC DFEBCA DFECBA DFCEBA DFCEAB DFCAEB.

For general m,n replace E,F by their whole ordered blocks, executing each block swap as a stable sequence of adjacent swaps. During those steps the square projection either stays fixed or makes the same one legal internal swap as above. Each inverted E/F pair contributes once, and only the A/E pairs pay twice. The order reversal symmetry of the square together with taking the inverse path yields the alternate route with two extra D/F or C/F swaps instead: explicitly interchange A↔D, B↔C, E↔F and reverse time. This preserves the forbidden diagonals AD and BC and exchanges the endpoints. Taking the cheaper of the two routes proves the formula.

To realize this as a threshold sign interval, put each independent spectator flip on a disjoint two-label packet with one positive and one negative baseline weight, with distinct centers well separated from the four-label block and each other. The centers cancel inside a spectator pair, while cross-packet signs are frozen by the larger magnitude. Every subset of spectator flips is therefore feasible exactly as assumed. Restricting to the five-label Segre resolution interpretation is not asserted.
