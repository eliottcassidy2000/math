# Minimal split covers and dual hulls for a marked flag grid

Take a finite decreasing grid of flags in a finite-dimensional vector space W over a field. Write F(t) for the common intersection at the named grid cell t, J(t) for the sum of its strict successor intersections, and c(t)=dim F(t)/J(t). The [finite flag test](https://github.com/eliottcassidy2000/math/blob/96718c14359f26198746119eea20a53d1a849601/research/absolute-shtuka-finite-flag-splitting-conditional-rank-test.md) shows simultaneous splitting iff sum c(t)=dim W. The same data give a *minimal enlargement in each direction*, and the two costs can be very different.

## Minimum split cover, uniqueness and gauge

A split cover is a split grid E and a linear map pi to W satisfying pi(E_at_least_t)=F(t) for every marked cell t. Set C=sum c(t). Choose one lift to F(t) of each vector of a basis of F(t)/J(t). Put a separate line for each lifted vector exactly at grade t and map to its chosen lift. Descending induction gives a split cover of dimension C. Any split cover requires at least c(t) lines at grade t: strict higher grades already map into J(t), so only the component of grade exactly t can surject onto F(t)/J(t). The minimal number of extra dimensions is C−dim W.

Any two minimal covers are isomorphic over W and the flag grid. Lift each homogeneous basis vector's image into the corresponding upper-cell space of the second cover. The resulting filtered map commutes with the maps to W and has invertible diagonal blocks, because both maps on exact-grade quotients are isomorphisms. Its inverse is filtered too. For a particular minimum cover let K be its kernel and E_t its chosen grade spaces. All automorphisms over W are 1+u, where each u(E_t) lies in K intersect E_at_least_t. This condition forces all diagonal blocks of u to vanish; thus u is nilpotent and 1+u is always invertible. The number of independent parameters is
```
sum_t c(t) [sum_(s>=t) c(s) − dim F(t)].
```
This recovers the gauge freedom without treating the chosen complements as canonical.

## Dual split hull and the line-matroid dictionary

A split hull is a split marked space containing W such that each original flag is precisely the intersection of W with the corresponding split flag. Dualizing reverses each flag and replaces subspaces by annihilators. A split hull is equivalent to a split cover for the dual flags: strictness for one flag follows by duality, and strictness for *every intersection* follows here by defining the hull to preserve every dual sum of flags on the primal side. Explicitly the strengthened hull condition is W intersect (sum_i G_i(t_i)) = sum_i U_i(t_i) for each tuple, in addition to the individual flags. A minimum hull below always refers to this stronger named-sum condition. No equivalence to the weaker individual-flag condition is asserted.

For m distinct one-step lines whose span has rank r in ambient dimension d, the cover dimension is m+d−r. At a singleton cell one line contributes; the all-loose cell contributes d−r. All other intersections vanish. The reversed dual flags are the annihilating hyperplanes. At a subset S of marks, if S is not closed under span, tightening by a redundant mark leaves the entire cell unchanged, so c(S)=0. At a closed flat of rank at most r−2 two independent remaining directions yield two different hyperplanes of that cell, whose sum is the cell, again giving zero. Every rank-(r−1) flat contributes one. The top flat contributes d−r. Hence the minimum split hull dimension is the number of matroid hyperplanes plus d−r. In generic rank r the number of hyperplanes is binom(m,r−1).

For a tournament on n>=3 vertices, take the line of e_i−e_j at each arc, in W={sum x_i=0}. Its graphic matroid has rank n−1. Every rank-(n−2) flat is the union of the two complete graphs on the parts of an unordered nonempty bipartition: spans identify precisely the connected components. So the minimum cover uses binom(n,2) dimensions, whereas the minimum sum-preserving dual hull uses 2^(n−1)−1 dimensions. The marked arcs and the unordered cuts are different gluing budgets; changing the orientation does not affect this specific test. Even with the same ambient rank, no uniform polynomial comparison is possible for this family.

This is an ordinary linear-flag repair theorem, not a repair of the proposed arithmetic axioms. Atlas lenses: keep a gluing kernel instead of throwing away a shared bit; distinguish repeated marked ports from summary counts; and retain the actual structure of a tournament cut, not just the count of arcs across it.
