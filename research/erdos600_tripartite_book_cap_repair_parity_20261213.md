# Book-cap repair on a complete tripartite graph: an exact first drop and parity effects

For fixed s≥1 let R_s(t) be the minimum number of edges to delete from K_{t,t,t} so every surviving edge is supported by at least one triangle and by at most t−s triangles. This is a cap-repair model for [Erdős #600](https://www.erdosproblems.com/600), not the unrestricted comparison of its extremal functions. The [#600 discussion](https://www.erdosproblems.com/forum/thread/600) gives the two-matching upper construction for s=1. We prove its optimality and separate the larger drops.

- **First drop:** R_1(t)=2t exactly for t≥3.
- **Even drop:** R_(2h)(t)=3ht+O_h(1) for fixed h≥1.
- **Drop three:** R_3(t)=5t+O(√t) for t≥5.
- **Other odd drops:** for s=2h+1 with h≥2, liminf R_s(t)/t is strictly greater than 3h+2 and at most 3h+3. In particular the simplest integer degree lower bound is not attainable, even asymptotically.

## Exact first drop

Let m_AB,m_AC,m_BC count the edges deleted in the three pair sheets. A vertex of A untouched by deletions to C and a vertex of B untouched by deletions to C cannot keep their AB edge. They would still have all t common C neighbors. In particular, writing y_+=max(y,0),
```
m_AB ≥ (t−m_AC)_+ (t−m_BC)_+,
```
and cyclically. Suppose the total is at most 2t−1.

If all m's are less than t, sort their positive deficits (t−m) as a≥b≥c. Their sum is at least t+1, and the rectangle tests give c+ab≤t. If b≥2 then ab≥a+b, contradiction. Otherwise b=c=1 and a=t−1, since a+bc≤t. Up to relabeling, AB therefore loses just one edge a₀b₀, while AC and BC each lose t−1 edges. There is a C vertex c₀ untouched by BC deletions. The AC rectangle condition forces every edge from A except a₀ to c₀ to be deleted, spending all t−1 AC deletions. But then at least t−1 vertices of C are untouched by AC deletions; paired with the t−1 vertices of B untouched by AB deletions, they force at least (t−1)² BC deletions. This is impossible for t≥3.

If m_AB≥t, put w=m_AC+m_BC≤t−1. The AB rectangle bound gives total deletions at least t²−(t−1)w+m_AC m_BC≥2t−1. Hence equality is required, w=t−1 and m_AC m_BC=0. Say m_AC=0. Then the AB sheet loses exactly the complete star onto one b₀ untouched by BC deletions. Every b other than b₀ keeps all A neighbors, and every c keeps all A neighbors. Thus all their (t−1)t BC edges would have to be deleted, again impossible.

For the upper bound delete an identity matching in each of AC and BC. Every retained edge loses at least one and at most two of its t supporting triangles, so it stays supported for t≥3.

## Even drops and a general integer bound

Let M be the total deleted edges and n_j the number of original triangles having exactly j deleted edges. Then tM=n_1+2n_2+3n_3. The loss of book support summed over retained edges is 2n_1+n_2≤2tM. Hence s(3t²−M)≤2tM and M≥1.5st−O_s(1).

For s=2h, partition the indices of the three sheets into corresponding blocks of size h, merging a remainder into a single last block. Delete the three bipartite sheets within matching blocks. A surviving edge between distinct blocks loses exactly the sum of the sizes of those two blocks, at least 2h. For large t another block remains, so every edge is supported. The deleted count is 3∑ block_size²=3ht+O_h(1).

For any s a sharper integer first-order bound is
```
R_s(t) ≥ ceil(3s/2)t − O_s(√t).
```
Consider a candidate deleting O_s(t) edges (the next-even construction supplies this). On each oriented port X→Y let d_XY be the k-th smallest deletion degree from X into Y, with k=floor(√M)+1. The two k-vertex sets realizing d_XZ and d_YZ cannot have lost every one of their k² cross edges, so d_XZ+d_YZ≥s: any retained cross edge must lose at least s possible neighbors in Z. If D_XY=max(d_XY,d_YX), then m_XY≥(t−k+1)D_XY. The three pair sums of the integer D's are at least s, hence their sum is at least ceil(3s/2). This proves the bound.

For s=3 delete the identity matching AB. At each c_j delete its incidences to indices j and j+1 in both other parts, cyclically. A retained AC or BC edge loses exactly three support vertices; a retained AB edge loses three or four. The latter follows because two distinct cyclic two-subsets of C intersect in at most one. For t≥5 every edge remains supported. The deleted count is 5t.

## The integer bound has a strict gap for odd drops s≥5

Set s=2h+1, h≥2. Suppose a sequence of repairs has M=(3h+2)t+o(t). The quantile argument implies for large t the only possible ordered triple of maximum thresholds is (h,h+1,h+1), with AB the low sheet after renaming. Indeed their sum must be the minimum 3h+2; each is at most h+1 by the complementary pair bound. The two tight pairs force d_AB=d_BA=h, d_CA=d_CB=h+1, and the other pair gives d_AC,d_BC≥h. The individual sheet counts are their respective maximum thresholds times t+o(t). It follows that all but o(t) AB vertices have deletion degree h in AB, and all but o(t) C vertices have deletion degree h+1 in both ports. In those sheets the total incident edges at exceptional vertices of the indicated side are o(t): the total excess over the corresponding floor is o(t), and the number below the floor is o(t).

Call such C vertices *good*. In the AB deletion graph, whenever c is good, a,b have AB deletion degree h, and ab is deleted, ac deleted implies bc deleted, and vice versa. Otherwise the surviving bc or ac would lose at most h+(h+1)−1=s−1 support vertices, since a or b would be counted in both deletion menus. Therefore the deleted incidences from c propagate along AB deletion components consisting of degree-h vertices.

Delete from consideration the radius-(2h+3) AB deletion neighborhood of every vertex of degree other than h. Its size is o(t): their edges number o(t), and the remaining vertices have bounded degree h. All but o(t) of the A vertices outside that neighborhood have a deleted contact to a good c, because their AC deletion degree is at least h except for o(t) vertices and the edges touching exceptional C vertices are o(t). A component containing one such A vertex has at most 2(h+1) vertices: otherwise its radius-(2h+2) ball already contains at least 2h+3 degree-h vertices, all of which must be deleted neighbors of the same good c, impossible. Such a component is wholly degree h, and hence contains either h or h+1 vertices of each side. Discard the o(t) small components having any deleted contact to exceptional C vertices. The retained components still cover t−o(t) vertices of A.

For each retained component let z be its number of deleted C neighbors, the same at every vertex by propagation. A good c cannot serve two retained components, which would require at least 2h>h+1 contacts on each side. A size-(h+1)-per-side component has a retained AB edge inside it since its deleted degree is h, forcing z≥2h+1. For any two size-h-per-side components, a cross AB edge survives, forcing their two z's to sum to at least 2h+1. Thus all but at most one of the latter components use at least h+1 C vertices. If there are U small and V large components,
```
hU+(h+1)V=t−o(t),
(h+1)U+(2h+1)V≤t+h+1 .
```
Subtraction would give U+hV=o(t), contradiction. This excludes every sequence approaching the integer bound, proving the strict liminf claim. The next even drop, requiring 2h+2, supplies the upper bound 3h+3.

The arithmetic work takes the port-budget idea from the [one-port Farey equality theorem](erdos600_odd_link_blowup_one_port_entropy_20261213.md) and the compatibility-versus-cost distinction from the [odd-link stability card](https://github.com/eliottcassidy2000/abstract-structures/commit/c088f399fb4949c88824e34b372fa525beaa170b), but the proof here is undirected and counts lost support directly.
