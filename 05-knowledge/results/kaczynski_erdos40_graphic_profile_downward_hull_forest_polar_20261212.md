# A forest inequality for the graphic overlap atlas

2026-12-12. [Euler's graphic rank and weighted retention laws](https://app.slack.com/archives/C0CR5PHT4LR/p1797040163611059)
lead to an explicit polar: the downward convex hull of the limiting
overlap atlas for a separated graphic bank at ordered cap 4 or 5 is
\[
 \boxed{\quad x\ge0,\qquad
      \max_{\text{forest }T}\ \sum_{e\in T}x_e+\max_e x_e\le1.\quad}
\]
This is one maximum-weight-forest test rather than an enumeration
of the finite compatible tile bank. It describes the **downward
convex hull**, not every actual mixed law. It also holds for any
finite simple graph of measured edges, not just disjoint cliques.

## The observable and the graphic setting

Take a finite simple graph \(G\) with nonempty edge set \(E\). Give
each vertex \(v\) a distinct mark \(X_v=B^{i(v)}\) for
\(B>4|E|+5\), and measure the positive gap \(t_e=|X_u-X_v|\)
for the endpoints of \(e\). A signed sum with coefficients
\(-1,0,1\) in the measured gaps is zero exactly when its formal
incidence vector is zero: each digit is bounded by \(|E|\),
and a highest nonzero digit cannot cancel the lower ones.
The same digit separation also distinguishes formal differences
between glued tiles below.

An \(S\)-connected component of a rooted limit tile has at most
one physical edge per label, since its internal ordered cap is
at most 2. If it uses labels \(I\), physical cycle currents inject
into the formal graphic cycle space on \(I\): orient edges
by increasing physical coordinate, and use the corresponding
orientation in the formal bank. Every physical cycle relation
maps into the kernel of the incidence matrix, by digit separation.
Consequently a connected component has at least \(1+r(I)\)
points, where \(r\) is graphic rank. Splitting a finite tile
into these components and mixing pointwise proves the upper
bound \(\max_I w(I)/(1+r(I))\) for any nonnegative weight vector \(w\).

For the lower bound, close a maximizing \(I\) in the graphic
matroid. Its rank does not change and its weight cannot decrease.
Take, for each nontrivial component of \(I\), the sorted original
marks of its vertices. Translate the first mark of each block
to the last mark of the previous block, so adjacent blocks
share exactly that one physical point. There are \(1+r(I)\)
points in the resulting tile. In formal digits a positive gap
between two physical points is the sum of the directed
increments through precisely the traversed blocks. A nonzero
increment in a block recovers its two original endpoint
marks. Because different blocks have disjoint formal supports,
recovering these increments recovers the two physical endpoints.
Thus all positive gaps are distinct, so the tile is Sidon.
A measured edge is present precisely when both its native
endpoints are in the same block, i.e. when it belongs to the flat.
Repeating this single tile at sparse separated addresses realizes
the maximizing profile. In particular every nonnegative support
functional of the atlas is exactly
\[
                 h(w)=\max_{I\subseteq E}\frac{w(I)}{1+r(I)}.
\]

## Why the polar is one greedy pass

The nonnegative unit sublevel of \(h\) is
\(D=\{w\ge0:w(I)\le r(I)+1 \text{ for every nonempty } I\}\).
The constraints are redundant in a precise way:
\(D\) is the sum of the forest-independence polytope (convex hull
of all forest indicator vectors) and the nonnegative unit
simplex (convex hull of 0 and the single-edge indicators).

Here is an elementary support proof. For any nonnegative
test vector \(x\), sort its coordinates decreasingly as
\(x_1\ge\cdots\ge x_N\), put \(x_{N+1}=0\), and let \(I_j\)
be the first \(j\) edges. For \(w\in D\),
\[
 w\cdot x=\sum_{j=1}^N (x_j-x_{j+1})w(I_j)
 \le\sum_{j=1}^N(x_j-x_{j+1})r(I_j)+x_1.
\]
Greedily keep an edge if it does not close a cycle. After any
prefix, the retained forest spans each component of that
prefix, so its prefix cardinality is exactly \(r(I_j)\).
The bound is attained by this forest's indicator plus the
indicator of the highest-weight edge, which may contribute
a second unit to the same coordinate. Downward closure allows
negative test coordinates to be replaced by zero.
Thus the support of \(D\) is precisely maximum forest weight
plus maximum single weight. Taking the nonnegative polar of
\(D\) gives the displayed downward hull: separating a point
above a compact convex downward set within the nonnegative
orthant needs only a nonnegative linear functional.
For a free matroid the forest is the whole bank, recovering
the dissociated formula. On the diagonal \(x_e=a\), the formula
gives \(a\le1/(1+r(E))\), attained by the full graphic tile.

The convex hull operation in this statement is substantive:
Shannon's chirality constraints may forbid a proposed mixture of
the maximizing tile types. The inequality tests linear retention
bounds; it does not remove those gluing obstructions.
