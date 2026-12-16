# The two-margin decoder tolerates errors in the grid syndrome too

In the hypothetical 90-site Moore-57 equality layout, the [simultaneous two-shore repair](https://github.com/eliottcassidy2000/math/blob/b2e0525fd70958f5749fc777a22ecf8c48546f3e/research/moore57-support90-two-shore-noisy-margin-repair.md) uses the named two-packet grid as an intact syndrome for the two packet coverage banks. It still works under the following simultaneous corruption:
- In each anchor slice of either coverage bank, erase e positions and corrupt f, with e+2f≤9.
- At most **two** erroneous physical grid-edge incidences touch any fixed grid row, and at most two touch any fixed grid column. The edges in question are present/absent flips in the named grid graph.
- If the true total in each anchor slice is independently supplied (for example from the true cross degree of each named packet), the grid allowance rises to **three** per grid row and column.

This is a guaranteed radius of a particular decoder, not an assertion of optimality for the full graph read.

## Binary margins and an integer syndrome gap

True coverage slices are binary: for any packet, two different opposite neighbors cannot cover the same anchor, by no four-cycles. Fix one slice and its 45×90 named block matrix N. For two binary candidates let their difference have a entries +1 and b entries −1, k=a+b. Initially the k columns have total unsigned mass 5k. The mass that cancels on one sign is at most ab, because each pair of opposite signed packets can meet at at most one anchor. More explicitly, at anchor i with Aᵢ positive and Bᵢ negative blocks, min(Aᵢ,Bᵢ)≤AᵢBᵢ, and ΣAᵢBᵢ≤ab by the pair-intersection property. Thus
```
||N(x−y)||₁ ≥ 5k−2ab ≥ 5k−2 floor(k²/4).
```
For 1≤k≤9 the latter sequence is 5,8,11,12,13,12,11,8,5. If slice totals are fixed, a=b and the minimum over nonzero k≤9 is eight. Two candidates both agreeing with the noisy margin slice except for f positions have k≤e+2f.

The [grid matching formula](https://github.com/eliottcassidy2000/math/blob/3225f33ebd63310e978c03e0958f18781d3b9fb2/research/moore57-support90-cross-packet-grid-matching.md) gives syndrome M(i,j) by counting grid edges between row i and column j and subtracting 32. In a real pair grid there are no within-row or within-column edges. Discard any reported such edges before decoding, since they are known errors. An edge from cell (i,j') to cell (i',j) contributes once to M(i,j) and once to M(i',j'). These are distinct rows and columns. Consequently a physical flip touching a row or column changes its syndrome by at most one in integer ℓ¹. If two candidates both fit the measured syndrome slice with radius two, their syndromes are at distance at most four, below five. The fixed-total case uses radius three, so six is below eight. This works independently on the two shores. Enumerating compatible binary completions and retaining one within the specified syndrome radius gives an exact (not computationally optimized) decoder; the [two-margin reconstruction](https://github.com/eliottcassidy2000/math/blob/381cdd5113d9e5b2263ea058cc75dfc84a0fdaef/research/moore57-support90-grid-margins-linear-program-unique.md) then recovers the cross edges.

The use of marked endpoint errors is analogous to [Gilbreath's two-apex noisy interval problem](https://github.com/eliottcassidy2000/math/blob/9e960092ed7e27bb2559abe63be65de57cdbbd7f/research/gilbreath-two-apex-distinct-interval-one-error-bank.md), but here each physical error couples two different syndrome coordinates and the gap is in integer ℓ¹, not parity. No existence or exclusion claim follows.
