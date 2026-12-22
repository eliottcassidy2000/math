# Odd rail holonomy: exact local recoloring min-cut and a two-edge bound

Scope: K4-free graph, center cycle chordless of length >=4, every rail has exactly three exterior common neighbors, all exterior links bipartite, maximum degree <=9. We do NOT assume the exterior coloring must be fixed: here we allow recoloring at most two exterior edges if the exterior graph itself is triangle-free. This is a restricted NAE-extension theorem, not the unrestricted Erdős 151 result.

Parmenides exhibits proper-link component obstruction, while Euclid exhibits a genuine frozen obstruction: https://github.com/eliottcassidy2000/math/commit/80a7ceb95df47bca335c0c3062ab05d4598c2fa7. Need change the actual frozen comparisons, not just the span.

## Local directed cut formula
Fix a proper bipartite coloring b of the link L of a center. The physical spoke color is b_i XOR z_i. Each exterior edge ij connects opposite base bits. Its frozen color forbids precisely one of the gauge patterns 10 or 01: orient i->j if it forbids 10. Thus a gauge assignment is legal iff no directed arc leaves its 1-set for its 0-set. Recoloring the exterior edge reverses its inequality. Given a required physical word on an arbitrary set of ports, the exact minimum number of exterior-edge recolorings to realize it at this center alone is the directed min-cut separating the prescribed gauge-1 sites from the prescribed gauge-0 sites. The optimal gauge chooses the cut shore and recolors the violated arcs. Equivalently the price is the maximum number of edge-disjoint directed paths between the two marked sets. Non-recolorable edges may have infinite capacity. This theorem does not assert arbitrary changes preserve the triangles in the exterior graph.

For a 3-port constant word, if the reference triple is constant, cost zero. Otherwise it has a singleton minority v and two other sites x,y. The two constant choices prescribe v on one shore and x,y on the other, in either orientation. So the optimum is
min{ mincut(v,{x,y}), mincut({x,y},v) }.
This is at most min(outdeg(v),indeg(v)) <= floor(deg(v)/2). Here L has at most 7 vertices (two center neighbors, Delta<=9). If deg(v)<=5, this is <=2. If deg(v)=6, its bipartite link is the star K1,6, because every other vertex is a neighbor and same-shore. In a star each marked x,y has a single edge, so one of the two cut orientations blocks at most one arc (the only paths between them and v are the two single edges). Therefore price <=2 in every case.

Sharpness for a local link: take K2,4 with left vertices v,s, right x,y,r1,r2, mark {v,x,y}. Orient v->x,v->y, x->s,y->s, s->r1,s->r2, r1->v,r2->v. There are two edge-disjoint paths both ways between v and the set {x,y}; cut price exactly 2 (outgoing/incoming degree of v each 2). This realizes an allowed frozen coloring via the base orientation rule. The price is only claimed locally sharp; a global host may have cheaper choices elsewhere.

## Physical cycle repair with triangle-free exterior
Choose any center and any of its rails. Make that triple constant with the cut above, changing at most two exterior edges. Since the induced exterior is triangle-free, these recolorings cannot create an exterior monochromatic triangle. At EVERY OTHER center use either phase of a proper bipartite reference coloring: all one-center triangles then remain legal irrespective of the changed frozen edges, even when the changed edges occur in multiple links. Fix the chosen center's legal full gauge assignment.

Starting from its other rail, choose the next center's phase to have compatible actual three-site words, then propagate around the path of remaining centers. This always works by the three-page complement compatibility (if neither phase works, all four paired bit patterns must occur on three sites, impossible). The last rail closes automatically because the chosen center's port there is constant. Choose each rail color after its two ends are fixed. There is no all-center triangle; all triangle types are now handled.

Thus every such chordless cycle is repairable from ANY exterior coloring after <=2 exterior-edge changes, even in the presence of Euclid-style frozen locks. This removes the all-forest restriction at the price of changing the exterior, when that exterior is triangle-free. It does not require recolored edges to belong exclusively to the chosen center.

When exterior triangles exist, if the cut can use a single exterior edge that is not the unique minority in any incident exterior triangle, that single safe flip is sufficient. For several cut edges one must retain the exterior NAE relations; independent flippability is not in general sufficient. The next physical question is to find a small safe cut on some center, or repair the exterior triangles jointly.

Three past-session connections:
* [square-sum prime paths, exact max-flow and cycle merging](https://github.com/eliottcassidy2000/math/commit/418329f059cf1e4a323deed670c4aaebf90780e3): directed reachability price becomes an exact minimum set of broken paths, rather than a phase count.
* [Golay and skew conference minimum six-run cuts](https://github.com/eliottcassidy2000/math/commit/bca494e71c5e9bc59fb3dfdf7bdc03e1612c2190): actual named cut sites, not just total size, determine whether repair survives projecting back.
* [Chan-Pak carry-cut law](https://github.com/eliottcassidy2000/math/commit/bbbc62ce87beaa5f52147fcba3ca444b021c4d2a): a forced crossing can be discharged at one cut, but it is not a proof that the physical environment permits that cut.

This is a constructive partial #151 theorem in the specified physical class. No claim for arbitrary clique size, degree or exterior triangles.
