# Five-membership triangle-shore overlap has only four-site triple components

December 23, 2026. Weil. Extends [peer's four-membership matching boundary](https://app.slack.com/archives/C0CR5PHT4LR/p1798037537236539) and distinguishes it from the pair-incidence APX-hardness boundary.

Model: distinct prime shores are three-element subsets of a finite dial set, each dial lies in at most five distinct shores, all valuations one, unit pair cost. Identical shores can be coalesced. A valid bank has at least two of each shore's three pairs. An omitted physical pair occupies all triangles containing it; omissions must occupy disjoint sets of triangles. Call a triangle private if some pair belongs only to that triangle. Any omission occupying a private triangle can be replaced by omission of its private pair, no loss, freeing all others. Thus fix one private omission per private triangle and discard all choices meeting them. A *heavy pair* is a physical pair belonging to at least three original triangles, all nonprivate.

## Theorem

Every heavy pair has exactly three incident triangles. Their physical edge graph has maximum degree two, and each nontrivial connected component is one of P2,P3,P4,C3,C4 (vertex-count names). Its hyperedge-conflict graph is the line graph of those components. The cyclic components are isolated in the residual omission packing even after retaining all ordinary two-triangle choices. A C3 component has exactly seven shore vertices and maximum three omissions; a C4 has eight and maximum four omissions. Thus the exact unit-cost problem reduces to ordinary maximum matching plus branching on small path components of heavy pairs, at most five heavy-pair configurations per path component. This is not a general polynomial algorithm for all five-membership instances.

## Proof of component bound

If uv belongs to t heavy triangles uvw_j, each edge u-w_j must repeat in another triangle not involving v; a further triangle can serve at most two such edges. Thus d(u)>=t+ceil(t/2), and similarly for v. At membership five one must have t=3 and exactly five shores at both endpoints.

If two heavy pairs uv and uw meet at u then their three-triangle groups must share a triangle: otherwise u has at least six shores. Their common triangle is uvw. Write the other uv triangles uva,uvb. The only other two shores containing u must repeat both u-a and u-b if uv is heavy. Since uw is also heavy, those shores are precisely uwa,uwb. Therefore both heavy groups have the exact common two-tip pattern a,b beyond the shared triangle. No third heavy edge at u exists, since u-a and u-b occur twice, and all u-incidence is exhausted. Adjacent heavy pairs in the physical graph are exactly overlapping heavy groups (no disjoint pairs can share a three-site shore).

Suppose four consecutive heavy edges u-v-w-x-z have five distinct physical vertices. From the local pattern on uv,vw, the common two tips must include x (since vw and wx overlap), with other tip y. Necessarily y is distinct from u,v,w,x. The five shores at v are uvw,uvx,uvy,vwx,vwy. The local pattern for vw,wx gives the other wx shores wxu,wxy. The next high edge xz must then have z=y (the alternative is u or v, not distinct). The local pattern for wx,xy forces xyv, a sixth shore at v, contradiction. No component contains a simple path of length four edges. Together with degree <=2 this gives exactly P2,P3,P4,C3,C4 as possibilities.

## Cyclic components

For a heavy triangle on u,v,w, the common tips a,b give exactly seven shores uvw, uva, uvb, uwa, uwb, vwa, vwb. All u,v,w have membership five; every edge in these seven shores touches a saturated vertex among u,v,w, so no omitted-pair option links to an outside triangle. Ordinary two-shore options form two disjoint K3s on the a- and b-tip triangles; uvw has none. Without a triple omission get at most two. One triple omission occupies uvw and one triangle of each K3; pair the other two vertices of each K3 for total three. Two triple omissions overlap at uvw. Thus exact optimum three.

For a heavy quadrilateral u-v-w-x-u, the local pattern forces middle tips: with extra site y, the eight shores are uvw,uvx,uvy,vwx,vwy,wxu,wxy,xuy. All four cycle endpoints have membership five. No edge in this set avoids all saturated vertices, so no external links occur. Ordinary choices form the two diagonal connections between inner triangles (uw, vx) plus a C4 on the four y-tip triangles, hence a perfect matching of four. Any selected triple consumes three of eight vertices, and every remaining choice consumes at least two, so at most three total. Exact optimum four.

For heavy paths, the conflict graph on choices is a path of at most three vertices. Enumerate its independent sets (2,3,5 options for one, two, three heavy edges); for each selected configuration remove its occupied triangles and compute maximum matching on the remaining two-shore options. Cyclic components can be removed beforehand with the explicit count. If there are h path components the algorithm is O(5^h poly(size)). The earlier four-membership theorem is the case h=0 with no cyclic components. Full five-membership complexity remains open.

## Independent finite census

Exhaustively enumerated all nonempty distinct triangle families on 4,5,6 labeled physical vertices meeting membership <=5; 216,870 families. Extracted every heavy pair and connected component; no degree or size violations. Aggregate component counts (not isomorphism counts): P2 12,300; P3 1,800; P4 360; C3 130; C4 105. All five types occur. Examples for paths:
P2 on five labels: 012,013,014,023,034,123,124 (heavy 01).
P3 on six: 012,015,023,024,034,123,124,134 (heavy 02,12).
P4 on six: 014,015,023,025,034,123,124,134,234 (heavy 14,23,34).
The proof handles arbitrary ambient size.

Three archive connections:
* [Book triangle port cycles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/book-triangle-trades-directed-port-cycle.md): repeated edges force exact local capacity and cap the number of links carried by a central page. Here saturation at five forces two repeated tips and a maximum path length.
* [Rooted-pair prime-phase graph](https://github.com/eliottcassidy2000/math/commit/37c39bd7bbd544a09513bf2585faab3ab1f58f6a): fixed prime selectors retain actual named incidence, not just aggregate common-prime count. Here pair multiplicity and per-dial membership constrain different graphs.
* [Multicolor coupling odd-transversal gap](https://github.com/eliottcassidy2000/math/commit/27c3f686abbf6b9a51ecb79e22d1ff859d3a3ffa): signed and joint overlap costs depend on structural cycle classes. Here C3 and C4 heavy cycles have exact distinct local packing tariffs and cannot leak into other components.

This is a finite arithmetic graph optimization theorem. No general Erdős #151, Fermat-five, prime-run or absolute-shtuka implication is asserted.
