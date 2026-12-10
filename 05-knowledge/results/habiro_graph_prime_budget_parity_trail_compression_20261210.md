# Exact graph compression of the Habiro witness-prime budget

This extends the [dyadic parity schedule](https://github.com/eliottcassidy2000/math/commit/ab5288d2b45d4b7e2a6eb20f650fb3d20b3b812e) from complete and complete bipartite graphs to arbitrary finite graphs. We work *within that schedule*: each ordinary slot holds at most two disjoint nonempty faces, the dyadic slot holds at most four, and each label's ordinary incidence parity equals its dyadic membership. A prime carrying only singleton witnesses is charged. This is an exact result for this model, not an existence result for an absolute shtuka.

## Normal form

Let G=(V,E) have all its graph edges and vertices as faces. The required faces R are its edges and the singletons of isolated vertices. Fix a disjoint dyadic family D of at most four faces, possibly empty, and let B=R\D. These required occurrences must appear in ordinary slots, so mark one occurrence of each as baseline. Let O be the symmetric difference of the odd-incidence labels of B and the union of the faces of D. Equivalently O is the set of graph odd-degree vertices plus isolated vertices, toggled by the *nonisolated singleton* faces in D. An isolated singleton in D removes its baseline occurrence and adds its membership target, so its defect does not toggle.

**Compression theorem.** There is an optimal schedule at each fixed D whose additional ordinary faces are a matching M in the induced graph G[O] together with one singleton at every vertex of O not matched by M. Moreover an arbitrary schedule can be put in this form *without moving the baseline or adding any slots*.

Proof: Regard every additional edge as an edge of a multigraph, and each additional singleton {v} as an edge from v to a dummy vertex *. The odd vertices among the original labels are exactly O. Pair all incident half-edges at each vertex except for one at every odd vertex. This decomposes the edges into circuits and trails with distinct odd endpoints, with at most one open endpoint at each vertex. Erase circuits. A trail consisting of one ordinary edge between two labels is kept. Every longer trail is replaced by at most two singletons: at each original-label endpoint retain only that endpoint, in the original slot of the first or last edge of the trail. For an endpoint at * retain nothing. A one-edge singleton is kept. A trail of length at least two has distinct first and last edge occurrences, and changing an occurrence to a subset never creates a collision in its old slot. The degree-parity effect on labels is unchanged. The kept ordinary edges form a matching because the open endpoints are distinct. Conversely every such matching and its remaining singletons give the prescribed parity.

## Two matching problems, not a search over arbitrary schedules

For each matching M of G[O], form the multiset S of baseline occurrences, the edges of M and the unmatched singletons. Its size is N=|B|+|O|−|M|. Form Q(S) on the occurrences, joining two exactly when their faces are disjoint. The exact number of ordinary slots is

    min over matchings M of [ N − ν(Q(S)) ],

where ν is maximum matching size. Each matching edge of Q saves one slot, and every pair in a schedule supplies such an edge. Minimize over disjoint D of size at most four and charge 1 if D is nonempty. This formula allows duplicate faces, does not count any uncharged helper primes, and does not silently identify minimizing block count with minimizing prime count.

## Dense case: one matching suffices, with a polynomial algorithm

For fixed D, put N0=|B|+|O|−ν(G[O]). The number d_v of occurrences at a label in any normal form is its baseline incidence plus 1 if v is in O, independent of M. Let Δ*=max d_v. If N0≥4Δ*−3, then the answer at this D is exactly ceil(N0/2) ordinary slots. In fact the condition can be sharpened by using the bound below per occurrence instead of the single maximum.

For a two-site face xy, the number of its conflicts with other occurrences is d_x+d_y−m_xy−1, where m_xy is its multiplicity. For a singleton x the number is d_x−1. Thus the minimum degree in Q is at least N−2Δ*+1 if Δ*≥1. If a maximum matching in Q leaves distinct x,y unmatched, they are not adjacent. Each matched edge receives at most two adjacency incidences from x,y, else the matching augments. Therefore deg(x)+deg(y)≤2|matching|≤N−2. Minimum degree at least (N−1)/2 rules this out; so all but at most one occurrence can be paired. Apply this to a maximum M at N=N0. The lower bound is simply two blocks per prime. Empty schedules are immediate.

In particular if |E|≥4Δ(G)+6 for a nonempty graph, this works for every D: N0≥|E|−4 and Δ*≤Δ(G)+1. Enumerating the disjoint dyadic families (at most quartic in the number of faces) and doing maximum matchings gives a polynomial-time exact budget in that range.

## The two smallest diameter-two Moore graphs

For C5, with no dyadic slot the five edges pair in two pairs plus one, for budget three. A dyadic slot contains at most two edges, so at least three edges still need two ordinary primes. Budget stays **3**.

For Petersen, |E|=15 and every vertex has odd degree. With e edges and s singleton faces at 2, O has 10−s vertices and N0≥20−e−floor(s/2)≥16. If D is empty this gives at least ten ordinary primes, attained with a perfect matching and the density test (Δ*=4). If D is nonempty this gives total at least nine. Take four dyadic edges out of one perfect matching. All ten defects remain; use a perfect matching for M. Then N0=16, Δ*≤4 and the ordinary count is eight. Budget drops **10→9**. Thus the C5/Petersen transition is exact for this graph pair: the dyadic slot is neutral on C5 but saves one prime on Petersen.
