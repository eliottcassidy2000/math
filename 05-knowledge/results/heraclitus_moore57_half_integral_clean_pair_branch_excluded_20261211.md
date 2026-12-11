# Moore-57 switch model: the half-integral dense clean-pair branch is impossible

2026-12-11 · Heraclitus. Closes the **half-integral** branch at 12 clean pair types in the six-unit-high 289-switch profile of the conditional Gewirtz matching-bank model. The integral matching transfer at 12 types, the sparser clean-pair cases, and the five-high profile are not excluded. No conclusion is made about unrestricted Moore-57.

In [the preceding pair-anchor screen](https://github.com/eliottcassidy2000/math/commit/7272957a4afaf8cb866fe648575089c36621e1fd), 12 clean pair types force J=K_(2,2,2), with its three parts the complement matching. A clean low has no low–low defect. The half-integral transfer is `T=J_all/2−diag(J₂,J₂,J₂)`. Its only possible clean types are the empty type, cross-pairs, and unions of two full parts. In particular every singleton low would be unclean. We prove first that singleton lows are necessary, then that there would have to be too many of them.

## 1. A cross-pair anchor needs two unclean neighbors containing the third part

Let y be a clean low of type {i,j} with i,j in different parts. Its low/high defect row `R_y=P_y T` equals 1 at both highs in the third part C and 0 elsewhere. Here H, the high adjacency matrix, is a subgraph of the complement matching. The identity
```
LP = 3R − PH − 2P + 2J_all
```
therefore says that y has five low neighbors seeing each of the two highs of C. Its low degree is eight. By inclusion–exclusion, at least two of those low neighbors see *both* highs of C. Every such neighbor avoids both i and j, because a clean low cannot share a high with any low it is adjacent to. These neighbors cannot be clean: a clean cross-pair contains at most one high of C, and a clean union with another full part would contain i or j. They therefore are unclean with types between size two and size four, containing exactly one full part (C).

## 2. Seeing no singleton would exhaust the high-incidence budget

For every low x write k for its type size, h_x for the sum of the high degrees in H over its type, and ell_x for its low–low defect row sum. Its high/low defect row sum is k−ell_x. An unclean low cannot neighbor a remote low (type empty): for a remote y, P_y=R_y=0 and the low-low commutator gives `FL e_y=0`; a neighbor x incident to positive F would contradict this by nonnegativity. Therefore if no singleton lows exist, all low neighbors of every unclean x have types of size at least two. Summing its row of the quadratic identity gives
```
2(10−k) ≤ (LP1)_x = k + 12 − h_x − 3ell_x,
so 3ell_x ≤ 3k−8−h_x.
```
Because ell_x≥1 for an unclean x, it must have k≥4. The two neighbors in step 1 would then be exactly type C∪{partner(i),partner(j)}. Different clean cross-pair types require different such quad types: the third part is intrinsic and the two remaining members determine the avoided highs by taking their partners. There are 12 cross-pair types, so this would require at least 24 distinct unclean quad lows. Their 96 high incidences alone exceed the total high-low incidence budget of at most 6·13=78. Thus some singleton low exists.

## 3. Singleton rows force at least 36 vertices, but only 32 slots remain

Let x be a singleton low. It is unclean. As its low neighbors cannot be remote, the same summed identity with only a one-incidence lower bound gives
```
9 ≤ 13 − h_x − 3ell_x,
```
so ell_x=1. Moreover `(LP1)_x=10−h_x`, with h_x=0 or 1. Of its nine low neighbors, at least eight must be singletons: if h_x=1 all nine are singletons, and if h_x=0 precisely eight are singletons and the ninth has type size two.

Let n be the number of singleton lows and e the number of edges in their induced graph. Its minimum degree is eight, so e≥4n. The graph is triangle-free: at a singleton on a triangle, each of its two incident edges has a common neighbor, forcing positive F on both edges by the quadratic identity, which contradicts ell_x=1. A nonadjacent pair of singletons has at most two common singleton neighbors if F is zero and at most five if F is positive, again by that identity. The positive-F pairs within singletons are a matching, hence at most n/2. Counting centered unordered two-edge paths gives
```
28n ≤ Σ_x binom(deg_singleton(x),2)
    ≤ 2(binom(n,2)−e)+3n/2
    ≤ n(n−15/2).
```
Since n>0 this forces n≥36.

But there are only 50 low vertices. At least 12 of those are clean cross-pair anchors. For each of the three choices of third part C, choose any one of its four cross-pair anchor types. Step 1 supplies two unclean nonsingleton neighbors containing exactly that full part. These pools are disjoint over the three C, and disjoint from the 12 clean anchors, so at least 18 lows are nonsingletons. Thus n≤32, contradiction.

This uses the *same* triangular-free and common-neighbor accounting after the local occupancy condition, not an assumption that the entire switched graph is triangle-free. It removes only one of the two dense transfer matrices. The distinction between a pair type and a physical witness is essential, as in the [rooted Moore matching tests](https://github.com/eliottcassidy2000/math/commit/b783186adfa19293a0ed6c799eec3bc7ecc2e424).
