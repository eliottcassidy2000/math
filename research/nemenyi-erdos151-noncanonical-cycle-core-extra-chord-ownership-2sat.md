# Degree-nine reduction for actual noncanonical private-page cycle cores, with extra chords

2026-12-22. Extends the [complete center-trail realization grammar](https://github.com/eliottcassidy2000/math/commit/5aa57c2d144e735d9510b7b5c950c97ad4623848), the one-sided agreement reduction, and the [five-site independent partition lemma](https://github.com/eliottcassidy2000/math/commit/bbb203724954b260179ae84ae54ea06265d33406). The conclusions are concrete smaller-counterexample reductions for triangle edge-NAE, hence for the K4-free clique-selector route to Erdős #151.

## Hypotheses

Let a simple K4-free graph G have maximum degree at most nine. Choose a union of vertex-disjoint *interaction cycles* in the interaction graph on retained physical edges (the physical host vertices may be shared arbitrarily). Every cycle interaction corresponds to one distinct physical triangle with a designated globally private pivot (on exactly that triangle in G). Each retained physical edge of the cycle bank lies in exactly two of these specified triangles. Assume each interaction cycle is either noncentered or a centered wheel of length at least six. Let U be the set of all physical vertices appearing in these specified triangles. Assume the induced graph G[U] has exactly the specified triangles: extra induced edges are allowed, but they belong to no triangle inside U. Call those extra edges chords. These hypotheses use the actual physical names, not a fresh-relay realization or any canonical profile.

**Theorem A.** If there are no extra chords, every legal frozen exterior coloring extends to G. There is NO page-cap hypothesis: retained edges may have arbitrarily many exterior receivers, limited only by maximum vertex degree.

**Theorem B.** Extra chords are allowed as long as every retained edge and every extra chord has at most two exterior receivers. This is automatic for retained edges under page cap four, but is an additional condition on extra chords. The same extension exists, even if intermediate feet coincide with other intermediate feet or centers elsewhere, and any number of cycles share host vertices. 

**Theorem C.** With arbitrary exterior page counts on all retained edges and chords, an explicit 2-SAT ownership test (described below) suffices for extension. The only new local failure shape is a two-site and three-site receiver group with one common site on a four-site frozen link, whose two cross-exclusive edges carry opposite frozen colors. Thus even a third outside page is not by itself a blocker.

## 1. One endpoint's equality is sufficient

Freeze a legal coloring after deleting U. For an exposed retained edge or extra chord uv, let R(uv) be the set of exterior common neighbors. The subset R is independent in G by K4-freeness. An exterior triangle uvx forces a bit for the interior edge only when the two spokes ux,vx have the same bit; then the edge must have its opposite. If all the spokes from u to its R(uv) have one common bit, every demand at uv is either that same opposite bit or absent, regardless of the spoke choices at v. So charge each edge with |R|>=2 to ONE endpoint, requiring its receiver group to be monochromatic there. An edge with <=1 receiver has no potential conflict and needs no charge.

The exterior link at each vertex of U is a triangle-free graph with its edge colors frozen. We need to assign spoke bits respecting triangle-NAE at each frozen edge and the charged-group equalities. These are independent local tasks. When complete, assign compatible bits independently to every retained edge and extra chord. Then each designated private pivot closes its own core triangle independently and has no exterior page by global privacy. All triangles have been handled because of the induced-triangle hypothesis.

## 2. Charging cycle edges without canonicality

For each noncentered cycle orient its actual closed center trail. Charge each transition edge to its tail occurrence, and each retained intermediate spoke to its run center. A single run of length r owns r consecutive retained spokes, so adjacent owned spokes cannot share an exterior receiver: their feet are joined by a globally private pivot, and any common exterior receiver would give that pivot another page. Charge all spokes of a long centered wheel to its center.

At a physical center v with noncentered occurrences, the support degree is at least the sum of r+3 for those occurrences, as in the complete center-trail grammar. This lower bound counts distinct retained spokes and the two adjacent private incidences per occurrence; it stays valid across cycles because specified triangles and retained cycle edges are distinct. A vertex may also play an intermediate-foot role elsewhere without adding any charged retained edge from that role. A repeated center thus has support degree at least eight. A long-wheel center has support degree at least six. A noncenter which is only an intermediate or rim foot has support degree at least three: its retained spoke and two incident private pivots are distinct.

Let b(v) be the number of extra chords incident to v. The number k of exterior link vertices at v is at most 9-d_support(v)-b(v). Chord ownership can be arbitrary initially; each owned chord adds at most one charged receiver group.

## 3. The exact finite local toolkit

The following statements hold for *any* frozen edge coloring of a triangle-free link.

- With <=6 sites and no charged group, a legal spoke labeling exists. If the link is bipartite, give opposite colors on its shores. Otherwise it contains an induced C5 (there are at most six vertices). Choose an alternating cycle labeling with just one equal pair, colored opposite its frozen edge. If there is an extra vertex joined to two cycle vertices, they are nonadjacent and at distance two on the cycle. Put the equal pair off their two-edge path, so they have the same bit; choose the extra bit opposite. If there is one or zero neighbor the extra bit is immediate.
- With <=5 sites and one independent charged group, an extension exists. For group size >=3 its complement has at most two vertices: give the group one bit and its complement the other, choosing the common group bit to avoid a possible edge of the complement (all group vertices are independent). For a pair A, let F_p consist of outside sites adjacent to A by a frozen p-edge. If A is colored p, those sites must be colored 1-p. If no (1-p)-edge joins two sites in F_p, the remaining at most three sites can be labeled: their induced graph is a forest. With two fixed sites the one free site can take p; with one fixed site color its unfixed neighbors p and any remaining adjacent free site 1-p (there is no triangle); with no fixed site use the bipartition. Edges to A of color opposite p impose nothing. Thus failure is possible only when a (1-p)-edge joins two sites in F_p. Failure for both choices p=0,1 would give two differently colored bad edges sharing a vertex y among the <=3 outside sites. Thus y has both frozen colors to A and neighbors both A vertices; triangle-freeness forces its two bad-edge neighbors to have no A-neighbor, contradiction. A singleton group is vacuous.
- With <=3 sites and any independent charged groups, an extension exists. Take equivalence classes generated by the group equalities. If all three are identified, at least two of the three candidate pairs are nonedges (the equality relations connect them), leaving at most one frozen edge; give the class the opposite bit. If an independent pair and singleton remain, give them opposite bits. The all-singleton case is bipartite.
- With <=4 sites and at most two independent charged groups, an extension exists EXCEPT precisely the following case: sizes two and three, overlap one, union all four sites, and both edges from the single exclusive site of the pair to the two exclusive sites of the triple exist with opposite frozen colors. To see this, disjoint nontrivial groups are two pairs, given opposite bits. For intersecting groups, identify their union. Any internal link edge must go between exclusive parts. If the union has <=3 sites, or both groups have size three, or one contains the other, there is at most one such internal edge, and giving the union the opposite bit works; any remaining singleton can be opposite the union. Only the 2/3 pattern permits two internal edges, both incident to the one exclusive pair site. Mixed frozen colors there prevent a common bit. All other cases work. In particular <=2 groups of size at most two are always harmless on <=4 sites.

An exhaustive independent check on all labeled triangle-free frozen five-site boards and one independent group gave 45,506 cases, no failure; on four sites with two independent groups, all 3,669 cases agreed with the exception. The last item is a sharp *colored* obstruction: the equality class can be nonindependent but still legal as long as its internal frozen edges do not require conflicting bits. No independent-class assumption is required.

## 4. Assemble the local budget table

For a **single-occurrence noncentered center** with r=1, if b=0 use k<=5 and one owned retained group. If b=1 use k<=4 and at most TWO owned groups (one fixed retained, one extra). If b>=2 use k<=3. For r=2,b=0 there are at most two owned nontrivial groups and they are disjoint by consecutive-spoke privacy, k<=4. If r=2,b>=1 then k<=3. For r>=3, repeated centers or long-wheel centers, k<=3 regardless of b.

For a **noncenter foot**, there are no fixed owned retained groups. If b=0 use k<=6 and zero groups; if b=1 use k<=5 and at most one group; if b=2 use k<=4 and at most two groups; if b>=3 use k<=3.

This proves Theorem A. For Theorem B every group has size<=2, so even the <=4/two-group rows are always safe. The result requires no fresh-intermediate or vertex-disjoint-host assumption.

For Theorem C, fix the cycle ownership from Section 2. Orient each extra chord using a Boolean choice of owner. The only cases where a new local mixed-color obstruction can occur are the <=4/two-group rows: at r=1,b=1 center, or at a noncenter foot with b=2. In the first case a bad combination gives a unit ownership clause forbidding the chord from being charged here. In the second it gives a binary ownership clause forbidding both chords to be charged here. Compute these clauses using the literal known receiver sets and frozen link colors. All other local rows are always safe. A satisfying 2-SAT assignment yields an actual extension. This is exact for the stated fixed-cycle-ownership/equality method, not a necessary and sufficient test for all possible NAE extensions.

## 5. Physical sharpness of the local obstruction and an actual extra chord

Take the core C_12² with successive rim edges retained and distance-two chords globally private. Add the extra internal chord 0-6 (no triangle inside the core uses it). Add exterior receivers a,b,c,d:
- a touches 0 and 1;
- b touches 0,1,6;
- c,d each touch 0,6;
- freeze exterior edges a-c and a-d with colors 0 and 1, respectively, with all other exterior edges absent.

The prescribed receiver groups at 0 are {a,b} for retained rim 0-1 and {b,c,d} for extra chord 0-6. They are individually independent. Charging both at zero would force all four spokes equal; the two opposite frozen colors make this impossible. Charging the chord to 6, and the rim to 0, works by Theorem C (at 6 the single triple is independent).

This is a genuine K4-free host of maximum degree 9, page cap 4, with all original private pivots global. Each core distance-two pair remains without exterior common neighbors; 0,1,6 contain only the two named core edges, so no K4 is created by b. The two frozen exterior edges are legal since they lie on no exterior triangle. The retained and extra chord depths give actual conflicting local ownership, not a synthetic table.

## 6. Earlier mechanisms

- [March S71g sparse-cycle versus completion obstruction](https://github.com/eliottcassidy2000/math/commit/151078f2df7b42abf7aa958b2ca1677e904705cf) distinguishes adding a single chord from completing an entire tournament. Our extra-chord test similarly separates a harmless extra edge from one which creates an unhandled core triangle or a new physical receiver constraint.
- [March S25g signed gap-pattern decomposition](https://github.com/eliottcassidy2000/math/commit/b8527e32fedc2e1f8ac234bef3e6b9615a1fa38e) distinguishes opposed and separated positions rather than simply aggregating gap lengths. Here consecutive owned spokes have disjoint physical receiver groups, but nonconsecutive overlaps are allowed and handled by the local partition.
- [Six-site Gilbreath fan-in-three spare positions](https://github.com/eliottcassidy2000/math/commit/e34c472c1ea802143df9cf3550089bcead95fce6) demonstrates the difference between an available spare site and a usable marked incidence. Our degree slack similarly shrinks as a physical extra chord is added; the four-site 2/3 exception identifies the exact position-sensitive obstruction instead of just counting page depths.

These reductions exclude actual noncanonical cycle supports and many non-induced completions from a minimum degree-nine K4-free selector counterexample. They do not assert every interaction cycle has no extra triangles, or prove #151 in general. The next target is actual cycle supports with additional *triangles* or a failed ownership 2-SAT certificate.
