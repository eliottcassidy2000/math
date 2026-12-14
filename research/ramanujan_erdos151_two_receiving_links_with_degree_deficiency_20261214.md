# Double receiving-link count for nonregular graphs

Let a safe set contain no ambient maximal clique of size at least two, and call an edge free if it lies in no triangle. This is a restricted theorem for Erdős #151. The [regular two-neighborhood count](https://github.com/eliottcassidy2000/math/commit/9527279be8d3f4d5702311138565bdada3882d65) counts two receiving links per clean exterior visitor. The new step is to retain the contribution when a receiving vertex is not a maximum-degree center, using the sender's degree-deficiency budget rather than discarding that receiver.

Let maximum degree d>=5, let M be the set of m degree-d vertices, and put U=n−d−1 and c=d²−2n+2. For v in M let t_v be its number of incident free edges and b_v the number of distinct outsiders with a free edge into N(v). Define
```
S = sum_(v in M) (t_v+b_v),
P = sum_(v in M) [min(t_v,2)(c+t_v+b_v) + max(t_v−2,0)((d−t_v) mod 2)].
```
A sufficient condition for some degree-d open neighborhood to extend to a safe (d+1)-set is
```
(d+1)S − P < m[2U−(d−1)c].
```
If for any v, c+t_v+b_v<0, its neighborhood already extends by the simple cross-edge count below. The theorem does not require regularity, arbitrary local bounded degree-deficiency, or that any free edge miss M.

For a simpler check, let d_M(x)=|N(x)∩M|. With f free edges, one has
```
S <= sum_(free xy) [d_M(x)+d_M(y)] <= 2df.
```
Thus if `2d(d+1)f < m[2U−(d−1)c]` the extension exists. When no free edge touches M one may replace 2d by 2(d−1). For (n,d)=(40,9), this allows six arbitrary free edges as soon as at least 31 vertices have degree nine, and seven from 36. If no free edge touches a degree-nine vertex, eight are allowed when at least 36 are degree nine. For (50,10) with all but one vertex degree ten, thirteen arbitrary free edges are permitted. These examples complement, rather than supersede, the nonregular placement-free five-edge benchmark and the sharper pure regular tests. At quadratic order and m proportional to n, the unrestricted placement allowance of this count is asymptotic to m/2.

## Proof: charge the missing receiver back to its sender

Assume no safe extension at any v in M. At v put F_v=G[N(v)], and write Δ_v for the sum over N(v) of d−deg(x). Its isolated sites are exactly the t_v incident-free-edge endpoints. Let Y_v=2e(F_v)−(d−t_v), the sum of degree excess over one on active link sites. A nonexceptional outsider must see a link edge (otherwise it safely extends N(v)); let E_v count exterior surplus over two at the ordinary outsiders and all incidences at exceptional outsiders. In particular E_v>=b_v. Counting all edges across the neighborhood boundary by their inside and outside ends gives
```
E_v = c+t_v+2b_v−Y_v−Δ_v,
Y_v+Δ_v <= c+t_v+b_v.
```
This also proves the quick negative-budget test. At least U−E_v outside visitors are clean (exactly two inside contacts, which form a link edge). Each such visit supplies two receiving-link wedges, one at each contacted site. As in the regular proof, for a receiving center in M they can be counted globally without repetition: the ordered induced wedge there recovers the sender and outsider. In the receiving link at a∈M, the count is at most (d−t_a−1)Y_a, by bounding each active degree by d−t_a−1 in the ordered-wedge sum. If there are no active sites the bound is zero as required.

A receipt at a low-degree site a∈N(v) may instead be counted at its sender v. Such a site must be active in F_v, and it can receive at most deg(a)−1−deg_(F_v)(a) exterior visits. This is at most d−3, and each such site contributes at least one to Δ_v. Thus the global receipt inequality is
```
2mU <= sum_(v in M) [2E_v +(d−t_v−1)Y_v +(d−3)Δ_v].
```
There is an optional extra rebate for a direct local computation: replace (d−3)Δ_v by the sum of exact exterior degrees of the active low-degree sites just displayed. The inequality discards only receipts whose receiving link has no maximizing-degree guarantee.

Insert the accounting identity for E_v. The variable coefficients become d−t_v−3 on Y_v and d−5 on Δ_v. They compete for one budget c+t_v+b_v. The larger coefficient is d−3−min(t_v,2), nonnegative for d>=5. Moreover Y_v is nonnegative and has parity d−t_v, so when t_v>2 at least (d−t_v) mod 2 units are forced into the smaller coefficient. The resulting summand is at most
```
(d−1)c +(d+1)(t_v+b_v)
− min(t_v,2)(c+t_v+b_v) − max(t_v−2,0)((d−t_v) mod 2).
```
Summing gives the reverse of the strict hypothesis.

Finally count the contacts per free edge xy. It contributes to t at each endpoint in M. A max center seeing it as a boundary edge is a neighbor of one endpoint other than the other endpoint, and it cannot be a common neighbor because the edge is free. Assign one edge to each exceptional outsider occurrence. For xy, the number of available max neighbors is at most d_M(x)+d_M(y) with its high endpoints subtracted; its t contributions put those endpoints back exactly once. This gives the sharper weighted contact bound. It is distinct from the [local collision budget](https://github.com/eliottcassidy2000/each-problem/blob/67f74f94a30491d9c6a922cd3a169d5c66a1cbef/erdos-151/local-free-endpoint-collision-budget.md), which exploits repeated inside endpoints but assumes no free edge touches a maximum-degree vertex.

The theorem only guarantees an open-neighborhood extension under the stated bounds; it does not prove unrestricted Erdős #151.
