# Exact one-lie capacity for unanchored-tree-first span protocols

For n≥3 unknown binary shores and one known zero anchor, restrict the protocol's first n−1 queries to forming a spanning tree on the unknown vertices, with no query to the anchor. The order and shape of that first tree may be adaptive, and all later chords may be adaptive and distinct. Then a budget n+k is sufficient **exactly when**
```text
n <= 2^(k+1)−2k−3       (k≥3).
```
The [unanchored path construction](https://github.com/eliottcassidy2000/math/blob/25ff4b16dd71372f2879cdbbab1bda011e19342f/research/gilbreath-binary-shore-one-lie-unanchored-first-path.md) supplies sufficiency. The extra one-unit obstruction comes from the first chord that closes a cycle through the previously isolated anchor.

## Capacity equality would force every repair to be balanced

On the all-zero branch use [Euler's two-constant-tape bound](https://github.com/eliottcassidy2000/math/blob/7fe43f1f18a72352738a95ca48db0afaf1f6d79e/research/euler-gilbreath-one-lie-two-constant-tapes-exact-budget.md). If p_j is the number of bridges first repaired by the jth closing edge, then p_j≤2^(k−j+1)−2, the number of closing edges is at most k−1, and Σ p_j=n. It follows that the only possible size above the path construction for a budget n+k is n=2^(k+1)−2k−2. At that size equality must hold for every one of the k−1 closing positions, so in particular p_j>0. We use the same harmless normalization as Euler: stop the all-zero branch as soon as its graph is connected and bridgeless. Unique decoding on that branch permits such an early stop.

For a closing edge in the anchor component, Euler's proof partitions bridge-indicator tapes by the sign of their revealed answer at the closing edge. If all its p_j bridges give the *same* sign, there are p_j+1 candidates on that branch: one tape per bridge, plus the zero tape with its lie on the closing edge. They are nested. There are c−1 free component merges when the prefix graph has c components, and the reveal occurs at n+1−c+j. The remaining localization budget is at most k−j, so
```text
p_j <= 2^(k−j)−1.
```
This is strictly below the equality capacity 2^(k−j+1)−2 for j≤k−1.

## The first closing chord incident to the anchor cannot be balanced

After the prescribed first tree, all unknown vertices already belong to one connected component. When the first anchor edge is queried, it joins the anchor to that component and makes the anchor a leaf. Before the next anchor edge is queried, its only edge remains a bridge. The second anchor query is therefore a closing edge whose bridge-tree path starts at the anchor leaf. The anchor lies on the same endpoint side of **every** bridge on that path. Consequently all repaired bridge indicators give the same sign on the closing edge, and the stricter bound just proved applies. This contradicts equality and proves necessity of the path capacity. For k≤2 the independent universal n+3 lower bound rules out n≥3.

## Necessary geometry in the one remaining unrestricted size
More generally an equality protocol at n=2^(k+1)−2k−2 cannot have the anchor incident to just one earlier edge when it first uses the anchor in a closing query. Thus at least two anchor edges must have been component joins by then, and some query to the anchor must occur before the unknown-only graph becomes connected. This does not resolve whether such genuinely interleaved protocols attain the exceptional size. It does show that varying the unanchored first tree or its query order cannot close the remaining gap. No prime realization is assumed.
