# All but one size per rung: the two-constant-tape bound
For n>=3 unknown binary shores and one fixed zero anchor, with each unordered signed-difference query available once, a budget of n+k requires

    n <= 2^(k+1)-2k-2.

The [unanchored-path upper bound](https://github.com/eliottcassidy2000/math/blob/25ff4b16dd71372f2879cdbbab1bda011e19342f/research/gilbreath-binary-shore-one-lie-unanchored-first-path.md) proves sufficiency with one less on the right. Here is the lower bound. The key change to the [anchor-sensitive bridge charge](https://github.com/eliottcassidy2000/math/blob/0d2af2d1abb2dbbf8865796231114efb85d356d1/research/euler-gilbreath-one-lie-bridge-anchor-trade.md) is to retain both constant tapes in a component that has not yet met the anchor.

Normalize a successful deterministic protocol to stop the all-zero branch as soon as its graph is connected and bridgeless. On that branch there are n joins and z closing edges. Let p_j be the number of newly repaired bridges at closing edge j, so sum p_j=n. For p_j>0 replace that chord’s zero report with a nonzero signed difference. Each repaired bridge gives a cut indicator consistent with the altered transcript: the only lie is its old zero report. Inside the anchor component, choose the sign collecting at least ceil(p_j/2) such nested indicators. Outside it, taking the same endpoint side of every cut gives p_j nested indicators.

In the anchored case include the zero tape on the component. In the unanchored case include both the all-zero and the all-one tapes on that component. These are the two endpoints of the same inclusion chain, not two disjoint families. Both constants report zero on every old comparison inside the component and both spend the lie on the closing chord. Outside this component the other components are independently constant, except the one containing the fixed zero.

The previous rank/localization argument now counts ceil(p_j/2)+1 nested candidates in the anchored case and p_j+2 in the unanchored case. If there are c components immediately after this chord, the reveal takes place at query n+1−c+j. At least c−1 free merges are needed in the anchored case, c−2 otherwise. Query a free component and the adversary answers zero, merging constants or copying a pinned coordinate; query only pinned components and the differences of nested thresholds take at most two values. Hence at least the ceiling of the binary logarithm of the relevant candidate count is also needed, disjointly. In either case, a budget n+k implies

    p_j <= 2^(k−j+1)−2.

As before z<=k−1: if z=k, the last query repairs a bridge and changing its report leaves at least two indistinguishable candidates with no reads remaining. The bound on p_j is automatic for p_j=0 since j<=k−1. Summing gives n<=2^(k+1)−2k−2.

The sufficient capacity and this necessary capacity differ by exactly one. Thus at most one size per k, or O(log X) sizes n<=X, remains unresolved by the two capacity formulas. The arithmetic model here is binary tape recovery, not prime adjacency.
