# Keeping the direction in the open-graph partial-name dictionary

Qiyuan (Alex) Gu's [Open Coloring Axiom manuscript](https://github.com/FireflySentinel/open-coloring-axiom/blob/009f77418682b7d9e41101015cd3600dbeb1223f/paper/oca.pdf), Observation 2.1, encodes an open graph by partial binary names: an incompatible pair is separated by one oppositely marked coordinate. In the finite tournament problem there is an extra mark: **all** separating coordinates must agree on the direction. This yields an exact finite width parameter. The underlying forcing result in Gu's Theorem 1.2 is a relative consistency result in ZFC; the manuscript reflects open-graph vertex names to a small family and continues to defeat colorings that use outside coordinates. The finite width result below uses the partial-name coding observation only, not that forcing theorem.

This is different from [Ramanujan's higher-arity switching obstruction](https://github.com/eliottcassidy2000/math/blob/294850ae8544d98eee45aa1c5c15517b1bab21ce/research/ramanujan_oca_tournament_switch_gluing_unbounded_arity.md) or [Cauchy's number of switched completions](https://github.com/eliottcassidy2000/math/blob/940f0c2b1bb2a4312cce6cd2bebe79e890a5e803/research/oca-partial-names-tournament-switching-completion-budget.md). Here the orientation is fixed, no switching completion is allowed, and the cost is the number of marked coordinates.

## Exact dictionary

Give each tournament vertex a word in {0,1,*}^k. For each arc x→y require at least one coordinate with (x,y)=(0,1), and prohibit (1,0) for that pair at every coordinate. The minimum k is precisely the number of directed rectangles S×T, with every edge oriented S→T, required to cover the arc set. From names take S as the 0-set and T as the 1-set in each coordinate. Conversely turn each cover rectangle into one name coordinate, using * on the remaining vertices. The equality holds whether overlaps of the cover are large or small.

It also equals the chromatic number of an explicit graph on the *arcs*. Two arcs x→y and u→v conflict if either cross arc x→v or u→y is missing, taking a loop as missing. Each color class has all of its tails pointing to all of its heads: check each such cross arc using two members of that class. The tail and head sets cannot intersect. So every color class sits in one directed rectangle. Conversely a rectangle covers an independent set of this conflict graph, and a cover gives a coloring by choosing one covering rectangle per arc. This is a genuine pair-conflict reduction for **fixed** directed rectangles; it neither detects obstructions for switching charts nor implies countable coloring of arbitrary directed spaces.

## Three exact cases

- A transitive n-vertex tournament needs n−1 coordinates. Its consecutive arcs are pairwise conflicting (one cross comparison is a loop or backwards), and the n−1 order-threshold rectangles attain the bound.
- A regular cyclic tournament on 2m+1 vertices, with forward differences 1,…,m, needs all 2m+1 coordinates. In fact for any Cayley tournament with connection set S in an additive group, if a step s∈S satisfies S∩(2s−S)={s}, all n arcs x→x+s conflict pairwise. For starts differing by d≠0, the cross differences would both have to be s+d and s−d. The regular cyclic tournament has this property for s=1, and the n tail stars give the upper bound. In Paley(7) one can also take s=1 in S={1,2,4}; this proof gives no such lower bound in Paley(11), where 4 and 9 sum to 2 modulo 11.
- A source, a cyclic triple, and a sink on five vertices need only three coordinates: use 000 and 111 for source and sink, and 0*1, 10*, *10 for the cyclic triple. No representation with two coordinates works: each name is a nonempty Boolean subcube, and pairwise separation makes the five subcubes disjoint inside only four Boolean vertices. Thus being transitive does not minimize this coordinate count among all tournaments of a fixed size.

More generally, at most k+1 vertices can use fully specified words: they must form a chain in the coordinatewise Boolean order, otherwise two opposite marked comparisons occur. Each other name occupies at least two Boolean vertices, so 2n≤2^k+k+1. Exponential capacity alone is not a constructive bound, but it is a useful universal obstruction distinct from linear rank and entropy costs.

## Finite check

A literal set-cover recursion over tournament arcs, using each nonempty tail set and its entire common out-neighborhood as a maximal head set, verifies all labeled n≤5 cases. The counts by optimal coordinate width are:
```
n=2:  1→2
n=3:  2→6, 3→2
n=4:  3→40, 4→24
n=5:  3→40, 4→440, 5→544
```
For a partial cover, pick one uncovered arc and try exactly the rectangles containing it, recurse on the remaining bit mask, and memoize the optimum. Enlarging the head set only aids coverage and preserves all arc directions, which makes the finite search complete. This proves the explicit finite counts, not a density theorem for random tournaments.
