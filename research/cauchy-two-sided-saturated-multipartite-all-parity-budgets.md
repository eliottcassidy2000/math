# Exact auxiliary budget for every parity pattern in the saturated multipartite bank

Consider a complete multipartite graph with 2^k−1 nonempty parts. Require the old axes and every cross-part pair to stay primitive and independent at every prime, for both an integral rank-k idempotent and its transpose. If t parts have odd size, the exact number of auxiliary, untested axes is
```
max(k−t, 0).
```
This completes the interval between [Riemann's exact t≤k result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/36ac40b277ce39b4fdc3afa4b9f9277bc7b28a2a/research/riemann-two-sided-mark-exact-multipartite-auxiliary-budget.md) and [Hardy's all-odd saturated construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/36053afa147c945131f6eeb7e6a1f851b52e5ded/research/hardy-shtuka-saturated-two-sided-graph-marks-no-extra-axes.md). The proof concerns these coordinate marks, not general integral or absolute-shtuka gluing.

## It is enough to build a unimodular pairing

Use two palettes of 2^k−1 primitive labels, with each pair independent at every prime on each palette. Let a_i,b_i be the selected labels of the ith part. On each even part balance the signs of copies on the dual side to total zero; on each odd part choose total +1 or −1. It suffices that the odd contribution S=Σ ±a_i b_i^T is unimodular, not that S already equals I. Multiplying the entire dual palette on the right by S⁻¹ normalizes the sum. Being integral unimodular, this does not change any rank test at any prime.

For t≤k assign the odd parts distinct standard axes and use k−t matching auxiliary axes. The mod-2 obstruction also works with unrestricted labels: each part is forced to one distinct nonzero color on each side, and every even part contributes zero mod 2. Rank k therefore needs ≥k−t extra axes.

## Base cases and the missing rank-four case

For k=2, t=3 take pairings (1,2,−), (2,1,−), (3,3,+), where an integer indexes its binary color, least significant bit first. The sum is I₂. For k=3, the following are selected odd-part pairings; reserve the remaining colors for even parts on each side. t=3 uses the three axes. At t=4 embed the full rank-two example and add the third axis. The remaining three cases are:
```
t=5: (1,2,−) (2,6,+) (3,4,−) (4,3,−) (5,7,+)
t=6: (1,1,+) (2,2,+) (3,3,+) (4,5,+) (5,6,+) (6,4,−)
t=7: (1,3,+) (2,6,+) (3,1,+) (4,5,+) (5,4,+) (6,2,+) (7,7,−)
```
The t=5 and 7 matrices are I₃. At t=6 the rows of S are (2,2,1), (1,2,−1), (1,1,1), with determinant 1. This case is a useful reason to normalize a unimodular matrix rather than insist on an entrywise identity before normalization.

For k=4, t=9 use the normalized rank-three t=6 on the lower hyperplane. Add three top labels (last coordinate 1), with primal lower parts 0,e₁,e₂ and dual lower parts 0,e₃,e₂. Give the first pair sign − and the others +. The last diagonal pivot is 1; its Schur complement in the full pairing is I₃−e₁e₂^T−e₂e₃^T, also unimodular.

## Padding by cancelling Boolean cubes

Inductively put a rank-(k−1) solution for t₀ odd parts in the lower hyperplane. On the top hyperplane use all binary colors with last bit 1. Old labels on the lower hyperplane might have undergone a unimodular normalization, but any primitive lower label remains independent at every prime from every top label, since the latter has last bit 1. Each full top palette on either side has the required pairwise unit minors.

For k≥4 split the top hyperplane into 2^(k−4) affine Boolean 3-cubes by varying three lower bits. Give every included full cube identical primal and dual binary labels and alternating signs on those bits. Its paired sum is zero: every matrix entry is a polynomial of degree at most two in the three bits, so its signed third difference vanishes. Designate the cube containing e_k. In that cube either take e_k alone with sign +, or take all seven other vertices with alternating signs with the omitted vertex e_k having sign −. In both cases the resulting paired sum is e_k e_k^T. Add any number of other full cubes. Therefore one may add
```
t₁ = 1+8j or 7+8j,      0≤j≤2^(k−4)−1,
```
odd top parts while increasing rank by one and preserving the normalized identity.

For k≥5, the available lower interval k−1≤t₀≤2^(k−1)−1 has at least six integer points. The top list starts at 1, ends at 2^(k−1)−1, and successive gaps are 6 and 2. The sum intervals thus cover every t from k to 2^k−2. The all-odd endpoint t=2^k−1 is the cited saturated construction. At k=4 the two top counts 1 and 7 give t=4,…,8 and 10,…,14; the separate Schur example supplies t=9, and the cited construction supplies t=15. This completes the induction. Both palettes extend across all even parts before the final unimodular normalization.

The added directions behave differently from [one-sided Boolean moment lifts](https://github.com/eliottcassidy2000/math/blob/72b1013a068e43e8f14d90820b1e7ac61a8c2465/research/gauss-coordinate-hypergraph-boolean-moment-lift.md): here a degree-two alternating sum is used to cancel pairing costs, not to introduce a new named read. The rank is controlled at every prime because each individual completed palette is integral and its cross-part ranks survive mod every prime.
