# Antipodal one-vertex extension attains the triangle-incidence floor at order 4k

Let Q be any doubly regular tournament of order 4k−1 (k≥1). Choose a vertex v. Add x with opposite incidence at every old u≠v:
```
x→u iff u→v,   u→x iff v→u.
```
Orient xv either way. Then the resulting order-4k tournament has minimum actual directed triangle incidence **τ=k−1**, exactly the universal upper bound from the [score-flow inequality](https://github.com/eliottcassidy2000/each-problem/commit/df761e6c6e1066d7cead74aaa64e1989a1355a46). It is near-regular, and exactly 2k−1 arcs attain the minimum.

## Proof

In Q every arc is in k directed triangles, every vertex has outdegree 2k−1, and every two distinct vertices have k−1 common outneighbors and k−1 common inneighbors (the latter follows from regularity). All old arcs retain at least k triangles after the extension.

If u→v in Q, x→u in the extension. The old third vertices y≠v giving x→u→y→x are exactly the common outneighbors of u and v, hence k−1 of them. In addition y=v contributes iff v→x. Thus t(x,u)=k−1+[v→x]. If v→u, u→x; the old intermediates for u→x→y→u are the common inneighbors of u and v, again k−1. The extra y=v contributes iff x→v. Thus t(u,x)=k−1+[x→v]. Each shore contains 2k−1 vertices, so exactly one shore gives the minimum. The edge xv has exactly 2k−1 triangular intermediates, whichever way it is oriented.

The two new endpoints obtain degrees 2k−1 and 2k; each other old vertex gains either zero or one outgoing arc, so every centered score is ±1. The local minimum out of the new arcs equals k−1; the cited global score-flow bound proves optimality among *all* order-4k tournaments. At k≥2, τ≥1 also gives directed diameter two and the exact vertex-fault threshold; at k=1 the zero threshold is still sharp.

## Infinite orders and generality

In particular take the Paley tournament on any prime power q≡3 mod4, with vertices F_q and arc i→j iff j−i is a nonzero square. Its standard quadratic-character identity, sum_x χ(x)χ(x+a)=−1 for a≠0, gives (q−3)/4 common outneighbors of distinct vertices and therefore the doubly regular parameters. Equivalently, translate and scale the quadratic product and count (y−x)(y+x)=a^2 to prove the character identity by elementary finite-field counting. Thus the exact floor is attained at every n=q+1, in particular infinitely many prime q≡3 mod4 (the usual Euclidean infinitude argument uses 4p_1...p_t−1). The extension works with any doubly regular founder, not only Paley. Existence at *all* orders 4k is not asserted.

Independent direct enumeration of every actual arc triangle incidence of the antipodal extensions of all 24 prime Paley tournaments 3≤q≤199 verified both τ=(q−3)/4 and exactly (q−1)/2 minimizing arcs. No Hamilton-path extremality is implied.

## Structural bridge

Deleting a vertex from a doubly regular carrier gives the preceding even-order sharp bound (already in the score-flow source). Appending its opposite gives the following even-order sharp bound. The extension is an actual graph operation, not a formal duplication of a score or a cyclic padding. Compare the archived [near-regular score transport cut](https://github.com/eliottcassidy2000/math/blob/632206d60f726d9032172851b94447af36c10239/05-knowledge/results/tournament-odd-score-balancing-gap-equality-and-stability.md) and the [paired doubling theorem](https://github.com/eliottcassidy2000/math/blob/0d8aa0df3f3863f9f365be5299d6581c98c536a0/01-canon/theorems/THM-4557-doubling-a-doubly-regular-tournament-keeps-its-automorphism-group-hyp-9162.md). Unlike full substitution into a two-vertex fiber (which has an internal edge with zero triangles), the opposite-incidence two-site pair has 2k−1 triangle witnesses on its joining edge. This is precisely the named-interface repair. The next test is for sharp orders not adjacent to a known doubly regular tournament, or to characterize all equality cases.
