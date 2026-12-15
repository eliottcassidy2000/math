# The 6,300 Hoffman–Singleton pentagon stars are one orbit of omitted labels

[The exact census](https://github.com/eliottcassidy2000/math/blob/9c49a3a62d623f23ff90b53eaa8dc92e6fec9aef/research/hoffman-singleton-optimal-observation-6300-pentagon-stars.md) shows that every optimal 26-site remainder is five pentagons attached by bridges to one hub. There is a local geometric parametrization of those remainders, not just a weighted orbit count:
```
hub v (50 choices)
+ unordered pair of unused neighbors of v (21 choices)
+ one omitted label in their six-edge branch matching (6 choices).
```
The six labels are the exceptional six-point action of S₅, equivalently its six Sylow-5 subgroups. In particular all 6,300 remainders are in one automorphism orbit; the marking explains why a fixed chart's shore counts need not be invariant.

## The unused branches carry a one-factorization of K₆

Fix root v and unused neighbors s,t. Take the perfect matching between their two leaf branches, indexed by a common set E of six labels. For each of the five active neighbors u, define p_u on E by going from the s leaf through its match in the u branch to the t branch and reading its matched E label. In ordinary pentagon/pentagram coordinates it suffices to take v=25, s=27, t=28 and u=0,5,10,15,20 in order: the [Hoffman–Singleton vertex stabilizer acts as S₇ on the seven neighbors](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v11i1r77/pdf/#page=27), and the graph is vertex-transitive. The s leaves are (2,7,12,17,22,29), with t partners (3,8,13,18,23,26). The five permutations, written by images of 0,…,5, are
```
543210   250431   435102   104523   321054 .
```
They are five fixed-point-free involutions, and their fifteen transpositions are exactly the fifteen edges of K₆. Thus the five active branches are themselves the five named factors of a one-factorization of the six matching labels.

## Why one omitted mark fixes the entire bank

In a pentagon star, each active neighbor u is the hub's sole bridge to a pentagon. Its two adjacent pentagon sites are in its own leaf branch. The two remaining sites of the pentagon cannot be in another active branch, because they would have an extra edge to that active branch's hub, in a different pentagon. They must therefore be endpoints of one matched pair of the unused branches. The five pentagons use five different matched pairs, leaving a unique omitted label j.

If e is the pair label assigned to u, the two u-leaves which complete that pentagon also have one adjacency each into the opposite unused branch. These additional adjacencies must land on the unselected pair, since otherwise they connect distinct pentagons. They have labels p_u(e) and p_u⁻¹(e), so e is forced to be p_u(j). Conversely this assignment gives a valid pentagon star for each j: in the canonical chart j=5 gives the whole P shore plus v. Translation of the five P rows gives transitivity on labels 0–4, and for j=0 the five cycles are
```
(0,4,29,26,1), (5,43,12,13,37), (10,48,22,23,32),
(15,33,7,8,47), (20,38,17,18,42).
```
In the displayed coordinate rule their only remaining edges are the five bridges to 25. This finite local check suffices for all choices of root and inactive pair. This parametrizes the star class directly; the cited exhaustive proof is still used for the assertion that no other 26-vertex shape is optimal.

## The six labels are the exceptional action, not six interchangeable copies

Fix v,s,t individually. The subgroup S₅ permuting the other five neighbors permutes the five factors and acts faithfully on the six labels: an element fixing all six would fix each distinct permutation p_u and hence each active neighbor. The action is transitive. Otherwise faithfulness forces one orbit of five and one fixed label (a faithful S₅ action on a disjoint union of sets of size at most four is impossible, since A₅ acts trivially on each). The fixed label bijects the five active factors with the other labels via its partner in each factor. The S₄ stabilizer of a partner would then permute the other four freely while preserving their perfect matching in that factor, which is impossible. A stabilizer of one of the six labels thus has order 20, and it normalizes its unique Sylow-5 subgroup; those normalizers have order 20 in S₅. This identifies the action with the six Sylow-5 subgroups, explaining the exceptional six-fold placement.

The [odd-cycle guard](https://github.com/eliottcassidy2000/math/blob/372b5e2302452fd86cab0cd68c2914bd5361da43/research/ferrers-sheet-balance-from-cycle-and-feedback-guards.md) supplied the observable, while the [six-factorization Petersen idea](https://github.com/eliottcassidy2000/math/blob/d286bf8907abc1559a73196c87cdbc3e3e186c0b/05-knowledge/results/six_factorizations_incidence_hexagon_19_20261208.md) suggested preserving this K₆ round robin, and the [Ferrers one-live-boundary rule](https://github.com/eliottcassidy2000/math/blob/999bdb2143261fe24be08d259e186205524ac282/05-knowledge/results/squaresum_ferrers_routed_zeckendorf_fork_20261209.md) suggests why an omitted label can recover a whole marked bank. This is the finite Hoffman–Singleton guard, separate from the pinned Hodge surface.
