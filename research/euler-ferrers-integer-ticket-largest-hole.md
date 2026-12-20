# Exact largest deterministic budget hole with integer tickets

Use the [integer-ticket panel model](https://github.com/eliottcassidy2000/math/blob/8375c5e3d244464bd0c42f34b808244bb8cd5d40/research/gilbreath-ferrers-panel-majorization-and-integer-tickets.md) off the golden point. Let r=ρ(1−ρ)², t=r/(1−r), and let p_1≤...≤p_m be label weights. Within a separation class normalize its total mass to one. The *largest* gap between attainable spends is exactly

    (1−r) max(0, max_j [p_j−sum_(i<j)p_i] − t).

To prove it, let Δ be the largest gap between consecutive subset sums of the p_j. Then Δ=max_j(p_j−sum_(i<j)p_i): every positive difference displayed gives an actual digit gap because later weights are at least p_j; conversely add one weight at a time and take the union of the digit set and its translate. The largest gap of the union is at most the larger of its previous gap and the distance between the two enclosing intervals. For the infinite spend set E, the first digit d puts one copy of E inside the closed interval [(1−r)d,(1−r)d+r], with both endpoints in E. An open hole is either in a gap between these intervals or is wholly inside at least one of them (any interval meeting the hole cannot have an endpoint strictly inside it). In the latter case its length is at most r times the supremal hole length. The between-interval maximum is ((1−r)Δ−r)_+. Therefore the formula follows by r<1, including zero.

Now enforce N equal tickets split among m positive labels, N≥m. The minimal possible Δ is exactly ceil(N/(2^m−1))/N: the ticket growth inequality with threshold D is feasible exactly when N≤(2^m−1)D by the integer-ticket theorem. Hence the minimum largest normalized hole is

    (1−r) max(0, ceil(N/(2^m−1))/N − r/(1−r)).

In particular the worst missed spend, measured from above using the nearest attainable spend not exceeding the budget, has exactly this supremum. For a physical class of mass W multiply by W. This prices the finite-ticket obstruction even when exact coverage fails. It concerns within-class spends; it does not assert optimal cross-class substitutions in the full deterministic risk problem.
