# Erdős #600: cap reduction at the same order by paying for actual lost edges

The [atlas's sparse-exception card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/sparse-exception-charging/README.md) treats the previous blow-up and overshoot arguments: those increase the order and pay an error. The [Farey odd-link card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/farey-odd-link-parity-two-fano-registers.md) says that at cap two, the triangle adjacency network is subcubic and can carry extra global constraints. This note makes two transfers to the *ordinary undirected graph* in [Erdős #600](https://www.erdosproblems.com/600). Neither settles the pointwise fixed-cap limits.

## Same-order repair: delete edges rather than merely declaring pages gone

Let G have m edges, each in at least one and at most D triangles. Write d_f for the number of pages on edge f, and S for the edges with d_f=D. A candidate edge e covers the members of S that are e itself or share a page with e. Let s_e be the size of this set. Give that deletion the price
```
c_e = 1 + sum over triangles T containing e of ∑_(f in T, f≠e) 1/d_f.
```
The sum of all prices is 3m: every page on f contributes its 1/d_f at both other edges. Each member of S is covered by exactly 2D+1 candidate deletions, its own edge plus two different incident edges on each page. Select a set of edges whose covering sets cover S; delete it from G, then prune any remaining edge with no triangle. Every surviving edge has at most D−1 triangles, because every originally full book lost a real page. Pruning cannot destroy a triangle, since a pageless edge sat in none.

The loss is at most the sum of the selected prices: an edge in the deletion set charges one, and a retained edge rendered pageless receives at least 1/d_f of credit for each of its lost pages. Double-counting charges only helps this bound. This is why merely removing a triangle from a list is invalid: restoring the union of the other pages can recreate all three of its edges.

Use weighted greedy set cover, pricing a newly covered edge by the chosen price divided by the number of newly covered edges. The sum of charges is the selected price. On a particular candidate's s_e elements, sorted in cover order, its j-th charge is at most c_e/(s_e−j+1), because this very candidate was available then. As each required edge occurs in exactly 2D+1 candidate sets, we get the deterministic estimate
```
edge loss ≤ (1/(2D+1)) ∑_e H_(s_e) c_e
          ≤ 3m H_(2D+1)/(2D+1),
```
where H_s is the s-th harmonic number and H_0=0. This is the [Chvátal charging proof](https://pages.cs.wisc.edu/~cs787-1/Chvatal.pdf) with the specific physical book price.

As a consequence, if F_D(n) denotes the optimum cap-D edge count, the relative adjacent difference F_D(n)/F_(D−1)(n)−1 is O(log D/D) uniformly in n as D grows. More locally, at *any fixed D*, if an extremizer for F_D(n) can be chosen with o(F_D(n)) saturated edges, then the adjacent ratio tends to one along those orders. Indeed only edges sharing a triangle with S (or in S) have positive s_e, there are at most (2D+1)|S| of them, and c_e≤1+2D. This isolates the dense-saturation case, which the proof does not eliminate.

## The exact cap-two dual, and a sharp saturated class

Let every edge be in at most two triangles. Put a vertex in D(G) for each triangle, joining two when they share an edge. This is a simple subcubic graph. An edge-supported cap-one subgraph of G is equivalent to a set I of faces with:
1. I is independent in D(G);
2. no unselected cubic vertex of D(G) has all three neighbors in I.

An independent set merely ensures the selected faces are edge-disjoint. An unselected face reappears in the union exactly when each of its three sides is supplied by another selected face. This is precisely condition 2, because a face has at most one neighbor across each side, and those neighbors are distinct. Conversely a cap-one subgraph is the union of its own triangles and must satisfy these two conditions. For a tree component of D(G), this rule also gives a local two-bit dynamic program: on a rooted node keep whether the parent was selected and whether the node is selected; allow child choices unless they violate independence or leave a cubic unselected node with all three neighbors selected; sum the optimal child scores. Thus the obstruction is local on the dual, but not captured by its ordinary independent-set count.

By [Lai–Montgomery–Poon](https://combinatorialpress.com/article/ars/Volume%20068/volume-68-paper-20.pdf), every connected subcubic graph except the five-cycle has a proper four-coloring in which degree-at-least-two vertices see at least two neighbor colors. On a five-cycle the cubic condition is vacuous, so an ordinary three-coloring works for this application. Every color class satisfies the two conditions. Thus if there are t triangles and m edges, one cap-one subgraph has at least 3t/4 edges, equal to (1+α)m/4 where α is the fraction of edges of book exactly two. If every edge has book two, it contains a cap-one subgraph of at least half the edges. This half is sharp for disjoint copies of K₄. This applies to the whole saturated class, not merely to a chosen surface or a color assignment of prescribed triangle orientations.

[Companion replay](hadamard_erdos600_weighted_book_repairs_replay_20261213.cjs): 6,162 physical descending repairs and 2,604 cap-two checks on supported graphs through six vertices. The ordinary graph's triangle multiplicities are recomputed after the repair, so the ghost-face condition is not assumed from a list.
