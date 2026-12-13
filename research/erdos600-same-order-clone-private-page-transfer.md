# Same-order clone transfer with an exact private-page repair budget

Start from the [one-vertex clone recurrence](https://github.com/eliottcassidy2000/math/blob/main/research/erdos600-single-vertex-clone-all-successive-gaps.md) and the atlas’s [one-port charging principle](https://github.com/eliottcassidy2000/math/blob/main/research/erdos600_odd_link_blowup_one_port_entropy_20261213.md). The recurrence pays an extra vertex. Instead retire a vertex and keep exactly those private pages the new vertex can inherit.

Let G have book cap r and every edge triangular. Pick distinct nonadjacent vertices v,w. Replace w by a nonadjacent twin of v. Then remove every old edge xy that had only the page w and for which x,y are not both in N(v). Write U(w;v) for that set. The resulting graph has book cap r+1, every edge is triangular, the same number of vertices, and edge gain exactly

    d(v) − d(w) − |U(w;v)|.

Proof: the old edges that could lose support on removing w are precisely those whose sole common neighbor was w. The new twin restores their missing page iff both endpoints neighbor v. Every edge selected for removal is now in no triangle. Deleting all of them simultaneously therefore creates no secondary deficit. Every edge incident to the new twin lies in a triangle copied from the old link of v: no old triangle through v could have used w, by nonadjacency. Each retained old edge gets at most one extra page. Twin-incident edges have the same book counts as their v counterparts, and those do not gain a page from the twin because there is no edge between the twins.

At cap one the private edges of w form a perfect matching on N(w): each neighbor x has exactly one partner in the triangle on wx. Thus the exact gain is

    d(v) − 3 d(w)/2 + |E(G[N(v) ∩ N(w)])|.

The final term is not a count of common neighbors: it counts complete pairs in the private-page matching. In the general cap-r case, |U|≤ r d(w)/2, since the link on N(w) has maximum degree r. Hence an extremizer with a nonadjacent high/low pair and d(v)−(1+r/2)d(w)→∞ certifies divergence of the adjacent cap gap along that family at the **same order**. If w is isolated this recovers the one-vertex clone gain without a size change. A bounded gap along extremizers instead forces the displayed inequality for every nonadjacent pair; this isolates a more uniform degree regime than the original size-changing recurrence. It does not settle that regime.

For why the matched overlap is essential, at cap one let the only triangles be (w,a,b) and (v,a,c), with b,c distinct and no other edges. The common-neighbor set is {a}, so the unique private edge ab is lost. Two nonadjacent vertices can have two common neighbors and no matched overlap, as in the graph whose only triangles are (w,a,b),(w,c,d),(v,a,e),(v,c,f). Conversely at cap two take the two pages (w,a,b),(v,a,b) on ab: the private test excludes ab already, so no removal is needed. The exact formula handles both overcounts without treating a supported edge as a page count.
