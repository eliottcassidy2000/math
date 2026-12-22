# Four forest demands: three monochromatic on one shore and one mixed

2026-12-22. This closes a mixed branch of the unrestricted-degree Hall-core repair beyond [Euclid's three-demand theorem](https://github.com/eliottcassidy2000/math/commit/e5844da4b53c15395daa8a97d521ee303ab6d4da) and [Weil's four monochromatic theorem](https://github.com/eliottcassidy2000/math/commit/21d4d9a21c9c3c73cb5a533ea854fe927ce61e9c). No restriction is imposed on degree, page count or clique size.

**Theorem.** Let S be a spanning forest of G, with fixed bipartition X,Y. Let C1,C2,C3,E be original maximal cliques of order at least two, unhit by S. Assume the first three are contained in X, and E meets both X and Y. There exist at most four host chords which together with S are triangle-free and hit all four original cliques. The same holds with X,Y interchanged. This is a partial case of the four-demand repair, not the unrestricted Erdős #151 theorem.

## Preliminaries

Use the safe-chord terminology and rigid-conflict lemma of Euclid's cited proof. For same-shore endpoints, a host edge is safe exactly when the endpoints have no common forest neighbor, i.e. distance not two. Every monochromatic maximal clique has a safe chord. If its safe chord is unique and its order is at least three, the clique is the chord endpoints and their unique forest distance-four midpoint.

The rigid-conflict lemma says: if every safe chord of a monochromatic maximal clique C conflicts with a fixed cross edge xy (x in C's shore), then C has the unique safe chord xu, where u is the first neighbor of y on the x-to-y path of length five. Here 'conflict' means the two edges with an S-edge form a triangle. We use this lemma exactly as proved in Euclid's note.

Choose safe chords e1,e2,e3 from the three monochromatic cliques with no common triangle, using the three-demand theorem. Suppose, for contradiction, that no four-demand repair exists. In any choice of three compatible X-shore chords:
- if some selected chord belongs to E, we are done;
- if a cross edge xy in E is compatible with all three, we are done (one cross edge cannot make a triangle with two same-shore chords);
- if E_Y contains a safe chord, this also finishes (it lies on the other shore).

Consequently E_Y is either a singleton or all its pairs have forest distance two. In the latter case its vertices have a common S-neighbor v. Each selected chord can block at most one row of E_X, and that chord has the form xu, x in E_X and u outside E_X, blocking y exactly if uy is an S-edge. The assumption of failure forces every row and column entry in E_X x E_Y to be blocked.

We will repeatedly use the following observation: with any other two X-chords held fixed, an alternative X-chord creates a new triangle with them only if it is their *unique* triangle-completing edge (and no such edge exists when they are disjoint or coincide). Replacing a chord by a duplicate of another selected chord is therefore harmless.

## Case A: |E_X| >= 3

Four or more rows are impossible to block with three chords. If exactly three, the chords must be x_i u_i, one for each distinct row x_i, and every u_i is S-adjacent to every y in E_Y. If E_Y has at least two sites, the forest forces all u_i identical, and that vertex extends E, impossible. Thus E_Y={y}. Not all u_i can coincide, for the same maximality reason.

Fix i and the two other chords. The cross edge x_i y conflicts with just e_i. If an alternative from C_i is compatible with x_i y but completes a triangle with the other two, it must be x_j x_k, with the other two outside endpoints equal. Then C_i contains x_i,u_i,x_j,x_k, so u_i is adjacent to all three E_X vertices and to y. This extends E, impossible. Thus EVERY C_i chord conflicts with x_i y; the rigid-conflict lemma gives dist(x_i,y)=5 with terminal neighbor u_i. Choose two i,j with u_i != u_j. Their x_i,x_j lie in different branches rooted at y at depth five, so dist(x_i,x_j)=10. The safe chord x_i x_j belongs to E and makes no triangle with the three chosen star chords: its two outside partners are distinct. This repairs all four.

## Case B: |E_X|=1, say {x}

If E_Y={y}, the sole cross edge cannot be blocked by xu with uy in S, since u extends E. Otherwise let v be the common forest neighbor of E_Y. No selected blocking partner u equals v, since that too would extend E. Each u can be S-adjacent to at most one member of E_Y: two would make a forest square with v. So |E_Y|<=3.

### B1. Three columns

All three chords are xu_i, and each covers a distinct y_i. Fix the other two and choose g=x y_i. Any safe alternative of C_i compatible with g must create a triangle with the other two, so must equal u_j u_k. But if that edge were in C_i, x and both its endpoints are in C_i, and the safe edge x u_j is also in C_i. It is compatible with g and duplicates an existing chosen edge, a repair. Hence every chord of C_i conflicts with g. Rigidity gives dist(x,y_i)=5 and its depth-four parent u_i. Yet all y_i are pairwise distance two (common parent v), impossible with these distinct parents.

### B2. Two columns, all three chosen chords are blockers

Label y1 as uniquely blocked by e1=xu1; the other column y2 is blocked by e2=xu2,e3=xu3, where u2,u3 may coincide. As in B1, every safe C1 alternative compatible with xy1 must finish the other two chords' triangle, and if that completion exists, C1 contains a duplicate compatible chord xu2. Thus C1 is rigid: dist(x,y1)=5 via parent u1. Because y1 and y2 have common neighbor v distinct from u1, dist(x,y2)=7.

For g=xy2, e1 is compatible. C2 and C3 each have a compatible chord by the rigid-conflict lemma (otherwise dist(x,y2)=5). If every choice of those two compatible chords creates a triangle with e1, each menu must be a singleton, of forms xw and u1w. The clique owning u1w also contains x (its original selected chord was blocked at row x). Therefore it contains xu1, a safe duplicate of e1 compatible with g, contradiction.

### B3. Two columns, only two chosen chords are blockers

Write e1=xu1 blocking y1, e2=xu2 blocking y2, and e3 blocking neither. If e3 is incident to x, the completion argument of B1 applies separately to each unique blocker: every alternative finishing a triangle immediately supplies a duplicate compatible chord at x. Then both y1,y2 are depth five with distinct parents, contradiction.

Otherwise e3 has no endpoint x. It cannot equal u1u2 (the selected three would make a triangle), so touches at most one of the u_i. If it touches neither, both C1 and C2 are rigid, with the same contradiction. By symmetry write e3=u2w, w distinct from x,u1,u2. Then C2 is rigid because e1 and e3 are disjoint, and dist(x,y2)=5 via u2; this implies dist(x,y1)=7. Thus C1 is not rigid for g=xy1 and has some compatible alternative. That alternative must complete the other two edges' triangle, so is xw. In C1, u1w must be unsafe: if safe it is compatible with g, is not xw, and gives a repair. Hence dist(u1,w)=2, and w is not an S-neighbor of y1 because xw is compatible with g.

If C3 has another safe edge besides u2w, there is such an edge compatible with g: otherwise all its alternatives use x and C3 contains the safe edge xu2 (because it contains x and u2), which is itself compatible with g and distinct from u2w. Use this alternate C3 edge together with e2 and xw. The only possible triangle completion u2w has been removed, so the repair succeeds.

If C3 instead has singleton safe chord u2w, its clique is not of order two (x is a common host neighbor of u2,w). Consequently dist(u2,w)=4. The forest distances are now dist(u1,u2)=4 via u1-y1-v-y2-u2, dist(u1,w)=2, dist(u2,w)=4. The tree median of u1,u2,w is y1, because its distance from u1 is (4+2-4)/2=1 on that path; hence w is an S-neighbor of y1. This contradicts the required compatibility of xw with g. All single-row cases close.

## Case C: |E_X|=2, say {x,z}, and |E_Y|>=2

At least one row has exactly one blocking chord. Take it to be row x, chord e1=xu. Then u sees every y by S. The other row needs at least two blocking chords: a single such partner would share at least two S-neighbors with u, hence equal u, which extends E. Thus the two remaining chords are e2=zv, e3=zw. Neither partner equals u, by maximality of E. Each covers at most one y (forest uniqueness), so E_Y={y1,y2}, with v adjacent y1 but not y2, w adjacent y2 but not y1. The three partners u,v,w are distinct.

For g=x y_i, the two other chords are compatible. Any C1 alternative compatible with either cross edge must complete their triangle, so must be vw. Every safe chord other than vw must conflict with BOTH cross edges, hence equals xu (the only common S-neighbor of y1,y2). Thus C1's entire safe menu is contained in {xu,vw}. If vw were also in C1, it contains x,v,w. Both xv and xw must be unsafe, as neither belongs to this two-edge menu. But dist(v,w)=4 via v-y1-u-y2-w, and any site at distance two from both v,w is its midpoint u, contradicting x != u. So C1 is rigid.

For cross g=z y1, the held e1,e3 are disjoint and compatible, hence every C2 alternative conflicts with g. Rigidity forces dist(z,y1)=5 with parent v rooted at z. Similarly dist(z,y2)=5 with parent w. But dist(y1,y2)=2 via u, so their parents rooted at z must coincide. Contradiction.

## Case D: |E_X|=2 and |E_Y|=1

Write E_X={x,z}, E_Y={y}. There is at least one blocker in each row, say e1=xu, e2=zv with u,v neighbors of y, u != v by maximality. If xz is safe, it repairs: a triangle with the three selected chords would require some same outside partner for edges at both rows. Such a pair cannot include a blocker (that partner would extend E); two nonblockers would leave only one of three chords to block both rows. Therefore xz is safe from all selected triangles. So assume dist(x,z)=2.

### D1. The third chosen chord meets a row

By choosing the row labels assume e3=zw, and x has just one blocker e1. If e3 hits E we are already done; w is outside E_X. By maximality w != u.

*Both e2 and e3 block z y.* Thus v,w are neighbors of y, and if distinct have distance two (if identical no triangle completion). A C1 alternative compatible with x y would have to complete triangle with e2,e3 via vw, which is unsafe or absent. Hence C1 is rigid: dist(x,y)=5 through parent u. With dist(x,z)=2, the z-to-y path stays in the same branch u at y and has depth 3,5 or 7. Hence neither C2 nor C3 can be rigid for z y via v,w != u: each has some compatible chord. Keep e1 and suppose every pair of these compatible chords creates a triangle with e1. Then each compatible menu is singleton, of forms x t and u t. The latter safe chord implies t is not a neighbor of y (both u and y are adjacent), since otherwise its endpoints have common S-neighbor y. But the clique owning x t also owns its original blocker z v' with v' in {v,w}, a neighbor of y distinct from u. That clique contains x,v'; dist(x,v')=6 via y, so xv' is safe and compatible with z y. It differs from x t because t is not a neighbor of y. Contradiction.

*Only e2 blocks z y.* Thus w is not a neighbor of y. For cross z y, the held e1 and e3 are disjoint and compatible, so C2 is rigid and dist(z,y)=5 via v. The distance-two x,z condition implies x is in branch v, at depth 3,5,or 7 rooted at y. C1 cannot be rigid for x y with parent u != v. A compatible alternative of C1 therefore exists and must be vw (to complete the triangle with e2/e3). Its clique contains x,u,v,w. Every safe chord of C1 compatible with x y must be vw, hence xw is unsafe: dist(x,w)=2. Since x has depth at least three, w stays in branch v; it is not a neighbor of y, so has depth >=2. Thus dist(u,w)=1+dist(y,w)>=3, and since both in X this is >=4. The safe edge uw belongs to C1, is compatible with x y (no endpoint x), and differs from vw, contradiction.

### D2. The third chosen chord is disjoint from E_X

It touches at most one of u,v: the edge uv has distance two via y and is not safe. If it touches neither, both C1,C2 are rigid since the held other edges are disjoint. Then x,z have depth five from y with distinct first branch neighbors, contrary to dist(x,z)=2.

Otherwise assume e3=vw, w != u, and C2 is rigid because e1,e3 are disjoint: dist(z,y)=5 via v. As above x lies in branch v at depth 3,5,or 7, so C1 cannot be rigid for x y via u. Some C1 alternative is compatible, and must be zw (triangle completion with e2,e3). Thus C1 contains x,u,z,w. But dist(z,u)=6 via y, so zu is safe, compatible with x y, and distinct from zw. Contradiction.

This exhausts the branch and proves the theorem.

## Archive transfers and scope

- [October Session74 Paley11 forest distance six and exact intrinsic backward cycle rank](https://github.com/eliottcassidy2000/math/commit/e5844b0f53b8d04d15f5dd02f77c053a6eb36e80) keeps actual forest-distance geometry instead of an arbitrary score proxy. The present conflicts similarly use distances two, four, five, six, seven and ten in the same literal tree.
- [Septenary 39 order-four exits and 32-cell certificate](https://github.com/eliottcassidy2000/math/commit/05d03d909b4dfc75c271d3d8a716c8f0c8274494) turns a tight covering capacity into an exact named-cell complement. In our one-row case three chord partners each can cover at most one physical column; the equality cases force the designated forest parents.
- [July LRC14 repaired four-leg proof assembly](https://github.com/eliottcassidy2000/math/commit/f4067bd1e7bef1a2a21fac1f070f8eeafdd59dd2) demonstrates why a case-specific verified repair is better than carrying an overstrong blanket condition. Here the simple cross-only repair sometimes fails, but a safe opposite-shore chord or exact shared-parent contradiction closes each actual obstruction.

The three-monochromatic split across BOTH shores and two-monochromatic/two-mixed four-demand cases remain separate. These arguments are unrestricted in host degree and clique size, so they advance the general Hall-core descent rather than only the degree-nine K4-free branch.
