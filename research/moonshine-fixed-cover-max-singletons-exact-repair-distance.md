# Shortest repair to the maximum-singleton end uses a weighted partial edge cover

This is the opposite endpoint to [Euler's minimum-singleton transfer distance](https://github.com/eliottcassidy2000/abstract-structures/blob/2edbf9ce818b9e421f6841ab82596c76809d2351/research/euler-fixed-cover-min-singletons-exact-repair-distance.md) and retains the current owners in the [two-matching frontier](https://github.com/eliottcassidy2000/math/blob/424399c850fc2f36ed7e407c3fd9009f19bd1622/research/moonshine-four-leg-fixed-cover-frontier-two-matching-law.md).

Fix a minimum cover of triples and a current legal assignment of all shared names. Vulnerable rows have exactly one private name and so contribute one ordinary edge on their other two names. Let U be the mandatory shared names, those with no nonvulnerable owner. Let W count shared names currently owned by a vulnerable row. Give each vulnerable edge e weight w_e, the number (0, 1 or 2) of its two shared names currently assigned to that row. Then the exact unrestricted number of single-name moves to an assignment with **maximum possible singleton rows** is
```
W - max {sum_(e in C) w_e : C is a minimum-cardinality partial edge cover of U}.
```
The maximum over an empty cover is zero. This is a weighted matching calculation; it applies to multigraphs of the named rows and does not claim that a Hamming-optimal path is monotone in the singleton count at every intermediate move.

## Why the overlap weight is exact

At the maximum-singleton endpoint the active vulnerable rows (the rows owning at least one shared name) are exactly a minimum-cardinality partial edge cover of U: every mandatory name needs one of its rows, whereas an optional name has a nonvulnerable owner available. For a fixed such cover C, keep every shared name whose old owner is nonvulnerable or is a row of C. Every remaining mandatory name can use a row in C, and every remaining optional name can use a nonvulnerable owner. Every chosen row really is used: an inclusion-minimal cover has on each row a mandatory name that no other chosen row covers. This argument respects each initial owner whenever compatible with the chosen active set. Exactly W-sum w_e initially vulnerable names move; any move sequence to that active set must move at least those names. Directly moving each to its chosen final row is legal in the element-assignment model, because each row can only acquire elements of its own triple. Private elements never move.

## One ordinary weighted matching

Use costs c_e=W+1-w_e if W>=2, and generally c_e=W+2-w_e. The latter choice is positive and makes minimum cost prefer minimum cardinality, then maximum retained weight, since all retained weights sum to at most W. For u in U let a_u be the cheapest cost of any incident vulnerable edge, allowing its other endpoint outside U. The cost of the best partial edge cover equals
```
sum_(u in U) a_u -
 maximum matching weight on the graph induced by U,
 where edge uv has weight a_u+a_v-c_(uv).
```
Negative benefit edges can be omitted. For an upper bound, take a matching and add a cheapest covering edge for each unmatched mandatory name. Duplicate additions only lower the actual nonnegative cost. For a lower bound, in any minimum-cost cover assign each demanded name to one covering edge; discarded edges cannot be needed at positive cost. Edges assigned two names are a matching, and edges assigned one name cost at least that name's a_u. This gives the reverse inequality and yields the minimum.

Thus the two endpoints of the same static frontier have different marked distance objects: one uses the incidence graph to create occupied vulnerable rows, the other a partial edge cover of required names to clear vulnerable rows. Counting endpoint profiles alone forgets which current owners may stay. This is a finite assignment result and does not include movement costs for rewiring the universal fillers or four-legs.
