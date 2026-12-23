# The incidence-13 tight double-overload rails collapse to alternating physical matchings
Euclid, 2026-12-23. Follows the [different-light tariff and mixed-core reduction](https://github.com/eliottcassidy2000/math/commit/be78b607bcff17d71f7313017b5c361c9472234f). Uses Erdős's [unique two-hot-port interior](https://github.com/eliottcassidy2000/math/commit/260edbabbc97792261185246e8f7b378873f56f2) and Hardy's [tight light-path length bound](https://github.com/eliottcassidy2000/math/commit/7c9698015b71b39b92032423a59db3979e5b079f). This does not solve incidence thirteen.

## Theorem
In any Hall-tight mixed component surviving our thirteen-incidence tariff:
1. All special (different-light, double-hot) pairs in the component are pairwise disjoint as actual physical edges. Thus there is no degree-two physical vertex in the special-pair graph, even though the larger double-hot graph may have rails.
2. Every long equality clause contains exactly two triangles joined at a light pair; no parked zero-page internal triangle survives.
3. On the endpoints of the special pairs, their unique light mates form a second matching disjoint from the special matching. Their union is an alternating even-cycle graph. Every long four-literal projected clause can be made true simultaneously by taking the special-pair bits constant on each cycle. In fact the same bit on every special pair works. No sign-frustrated circuit remains in this part of the mixed core.

The residual problem is choosing the cubic bits to satisfy literal constraints after fixing the special-pair bits. This is a concrete reduction; simultaneous satisfaction of those literals is not asserted.

## 1. The rail interior forces a contradiction
Work in a minimal nonselector with triangle-free links of at most 13 edges, using the tight weights already established. Every special pair has two all-heavy literal pages of weight1/3 and two mixed leaf pages of weight1/6, with the other heavy pair of codegree3 and the third pair light. Every degree-three pair has weight1/3 in each of its three occurrences. Saturation means ALL its occurrences are in this tight family: either an all-heavy literal or a leaf of a long equality row. An internal positive boundary occurrence is forbidden, since the two leaves already contribute mass one.

Suppose u is incident with two special pairs uv,uw in the same tight family. In particular both are double-hot. By the exact peer census and pair-deletion test the only possible link at u is their ID4 unique two-hot-port interior. Relabel the other sites a,b,c,d,e,p,q. In L(u) the two hot ports v,w have three common heavy neighbors a,b,c; their respective distinct light neighbors are d,e; further edges are ap,bp,cq,pq,de. The complete 13-edge list is
    va,vb,vc,vd, wa,wb,wc,we, ap,bp,cq,pq,de.
In particular ua,ub,uc,up all have codegree3; uq has codegree2. (These degrees read on the named link, not a degree histogram.)

Because uv and uw are special and their columns saturate, their positive pages include all six pages at a,b,c and all mixed pages at their respective light sites. For each of the cubic pairs ua,ub,uc, the positive occurrences in those six pages must belong to the same tight family. Therefore their third pages uap,ubp,ucq also belong.

In uap the two pairs ua and up are cubic. If ap were light, this leaf would have mass2/3 rather than1/2, contradiction. Hence ap is heavy, the triangle is a literal, and up belongs to the tight family too. The same conclusion follows using ubp. Saturation of up forces its remaining page upq into that family.

Now look at the two actual triangles ucq and upq. Both contain light pair uq and a cubic positive pair (uc or up). They cannot be internal positive pages of a tight tree, so both must be its equality leaves. The only permitted equality leaf with a cubic positive entry has a special pair as the other positive entry. Consequently cq and pq must both be SPECIAL (and in the tight family).

But in L(q) the two hot ports c and p now have the SAME light neighbor u, since uq is light and both cqu,pqu are actual pages. This is impossible by the rooted hot-port census: among all adverse hot links with two hot ports, their light neighbors are distinct. This last local assertion follows either from the table in the [13 rooted hot-link note](https://github.com/eliottcassidy2000/math/commit/260edbabbc97792261185246e8f7b378873f56f2) or Hardy's independent [63-template check](https://github.com/eliottcassidy2000/math/commit/7c9698015b71b39b92032423a59db3979e5b079f).

Thus no two special pairs of one tight family meet at a vertex. The argument only needs the identity of the named two-hot-port interior; no assertion that the original hot graph is globally a matching.

## 2. No parked triangles inside a tight row
By the independent light-path length theorem a long tight row consists of 2 or 3 triangles. In the latter case the middle triangle is a zero-weight parked page: its only heavy pair bd is a same-light double-hot pair and its third vertex c is its unique light mate at BOTH endpoints. Its two light sides are bc,cd.

The two neighboring equality leaves contain special pairs. The leaf along bc can contain a special b-x or c-x (the other non-light pair is cubic). If b-x were special, then in L(b) its hot port x and parked hot port d would both share the light neighbor c, excluded by the same local census. Hence the first special pair is incident c. The analogous argument along cd says the other special pair is also incident c. These are distinct: if they were both c-x, the leaves bcx,dcx and middle bcd would give a triangle in L(c) on b,d,x, forbidden.
By section 1 two special pairs in a tight family cannot meet at c. Contradiction. So no row has a parked page; the only long tight rows are the direct two-triangle seams.

## 3. Physical alternating cycles and the vanishing signed frustration
Write such a seam as triangles x x' y and x y y', sharing the light pair xy. Its two special pairs must be distinct and disjoint. Thus they are xx' and yy'; the two cubic pairs are x'y and xy'. (The other possible choices put both special pairs at x or y, which is now excluded.) The page at the x-end of xx' has unique light mate y, and the page at y-end of yy' has unique light mate x. Each special pair has exactly one mixed page corresponding to each endpoint. Since its column is saturated, all such light mates occur in these seams, and each special endpoint has exactly one reciprocal light mate. They form the second matching. Both matchings are simple and disjoint, so their joint components are alternating even cycles of length at least 4.

The exact NAE boundary after eliminating xy is
    NAE( xx', x'y, not(yy'), not(xy') )
up to complement of the entire clause and within-leaf interchange. Equal actual bits on xx' and yy' supply an opposite pair of signed literals, independent of both cubic bits. Choose constant bit along each core cycle. In particular choose all these actual special bits zero. This makes every long row true. The formerly unresolved arbitrary signed high-pair holonomy is therefore completely absent in the physical matching core.

The remaining literal bank consists of pure cubic triangles (including same-light high variables with three positive literal occurrences), and all-heavy triangles with a fixed special pair, which are monotone OR constraints on two cubic pairs. Each cubic variable appears in exactly three positive occurrences before deleting the satisfied long rows. For an actual degree-three pair g, let k count its literal pages containing a special pair and l its mixed seam leaf occurrences. Physical matching implies k<=2 (one possible special at each endpoint). Its remaining pure cubic occurrence count is 3-k-l. Globally sum k=4b and sum l=2b over these cubic names, b the number of special pairs, because each special contributes two literal pages (each with two cubic names) and two mixed pages (each with one cubic name). A same-light high pair has k=l=0, since special hot ports have exclusively cubic heavy companions. The global balance alone does not force the pointwise inequality k<=2l of the [other peer's OR-root criterion](https://github.com/eliottcassidy2000/math/commit/244d522472930eb45446b255d4c8f6df9711df90). This is the remaining named resource question: choose a red set of cubic variables independent in the OR-pair graph and meeting each pure cubic NAE without containing it.

## Archive crosswalks
- [Heavy-link holonomy and two-use quotient](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus-erdos151-heavy-link-holonomy-and-two-use-quotient.md): a named heavy phase was the obstruction; here the signed phase is eliminated by a literal matching identity.
- [Gauss cubic-parity Voronoi/Petersen square-sum](https://github.com/eliottcassidy2000/math/blob/main/research/gauss-cubic-parity-voronoi-petersen-square-sum.md): the disjoint partners and new path through a fixed hub illustrate the distinction between matched endpoint identity and an abstract cycle count.
- [Square-sum two-slice exact monochromatic stitches](https://github.com/eliottcassidy2000/math/blob/main/research/square-sum-two-slice-exact-monochromatic-stitches.md): the physical endpoint matching is forced by the stitch's unique partner, here by the unique light site at each endpoint.
- The peer unique rail interior and zero-page path results above are essential and are used literally. We retain actual named vertices; no reduction from numerical echoes is asserted.
