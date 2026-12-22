# Erdős #151: all physical cycles of uniquely forced repeating three-port receivers are reducible

Completes the cycle repair for the repeating chart from [the unique-port census](https://github.com/eliottcassidy2000/math/commit/c4cb49921e7d5987beee6631a6e9089efed3164a), extending [Euler's exclusive rail-triangle case](https://github.com/eliottcassidy2000/math/commit/805947723cee39dd2d3917a9ebe0ddfed954556e). No restriction on chord triangles or rail triangles is needed. This is a local physical reduction, not the full conjecture: a return may have multichoice centers or other bank states.

## A physical invariant missed in the bare port charts

At each center add back the predecessor p to the eight-site residual chart
A=(192,144,224,224,98,28,29,15), with p adjacent to P={0,1,5}, and successor port 4. The full link has nine sites. Its port degrees are 3 for p,0,1,2,3,4 and 4 for 5,6,7. Degree in the link at h is the actual number of triangles containing edge hv, hence the same at both ends of an edge. Call these edges low and high, respectively. The high ports are independent; the only low-low link edges are p--0,p--1,4--1.

Any all-center triangle therefore has at most one high edge. If all edges were low, each vertex would have to have a rail edge of the triangle incident to it, since every low-low link edge contains p or 4. But rail edges in any triangle are a matching, since predecessor and successor are never adjacent. A matching cannot cover three vertices. Thus every center triangle has exactly one high edge. The vertex opposite that high edge is low-low, so it must touch a rail in the triangle; there is exactly one rail. In particular the previous all-chord triangle possibilities cannot actually occur when every center has this full repeating chart.

For a rail h->w with third center t, the high chord is either h--t (source high) or w--t (receiver high). At the endpoint incident to the rail the high port is 5 or 6. In the receiver-high case, the low chord h--t must use port 1 at h, the unique low outgoing common mark.

## Exterior spokes and phases

Let S be any such actual directed cycle, with arbitrary chords; freeze a legal coloring of G-S. Choose a bit b_h for each center. On its exterior spokes give bit b_h to ports 1,5,6,7 and 1-b_h to ports 0,2,3. Since p and 4 are centers, the sole one-center exterior triangle with equal spokes can be 1--7. If both 1 and 7 are exterior, fix b_h opposite the frozen color of this edge. Otherwise b_h is free. On each rail h->w put 1-b_h; every triangle of that rail with an exterior third vertex is safe since Q={1,5,6} has constant outgoing spoke bit b_h.

For the following chord colors, all type statements refer to actual page count, not residual degrees:
- A low chord has ports 0,1,2,3 at both ends. Its exterior common-neighbor spoke row at h is constant b_h: all such neighbors are high, as the only possible low neighbors in the link are the two rails. If its two phases agree use 1-b_h, otherwise use 1.
- A high chord has ports 5,6,7 at both ends. Ports 5 and 6 are uniform with exterior common-neighbor bits 1-b_h, whereas 7 is mixed, having exceptional low site 1. If both ends are uniform, use b_h when the phases agree and 0 otherwise. If only one end is uniform, use its phase. All these choices make every triangle with an exterior third vertex safe.
- If both ends are port 7, use Euler's independent pair choice: when their named 1 sites coincide take opposite phases (all exterior agreements vanish); otherwise take equal phases (all agreements, if any, are 1-b_h, so color the chord b_h). Both phases are free because 7 is a center. Such pairs form a matching.

The remaining phase requirement is simply b_h=b_w on every receiver-high rail triangle h->w, t. This is well-defined (one low outgoing common mark 1 at h). Its source h is free because 1 is a center. Further, an endpoint of a 7--7 chord cannot be such a source. Indeed if both 1 and 7 were centers at h, their edge would make an all-center triangle with h. That triangle would have to use the rail between sites 1 and 7, since the two edges from h are chords. But the center at site 7 sees h through its port 7 as well, and port 7 is adjacent to neither rail in its full local link. Contradiction. Thus MM pair phases can be chosen first, along with all frozen phases. None of these assigned vertices has an outgoing equality requirement. Equality arrows are a subset of the directed cycle, with indegree/outdegree at most one. Propagate backwards along finite equality paths from their terminal phase (choose arbitrary if unassigned); any all-equality cycle has no fixed phase, so make it constant. All requirements are simultaneous and consistent.

## The all-center triangles

Write a for the phase at the endpoint incident to the high chord and rail. It equals b_h: in source-high case this is direct, and receiver-high case by the new equality. Let t be the third center. The rail bit is 1-a. The high chord has a uniform end at that endpoint. If mixed at t, it receives a and is already different from the rail. If uniform at both ends and b_t=a, it also receives a. If uniform at both and b_t differs, it receives 0. When a=0 this already differs from the rail. When a=1, the third phase is 0. The low chord has endpoint t with phase 0; whether its other phase is 0 (equal) or 1 (different), its color is 1 by the low-chord rule. That differs from rail color 0. This exhausts every center triangle.

Hence every exterior coloring extends across any cycle of the repeating unique chart. In a minimum obstruction a directed cycle made solely of uniquely forced original-family receivers is impossible: a two-port output cannot have a unique continuation, the other uniquely forced chart outputs to two ports, and the repeating chart's arbitrary physical cycle has just been repaired.

The unresolved global problem is therefore multichoice physical returns, not any all-unique cycle including the previously difficult shared marks. The argument is a page-degree consistency law combined with a one-direction phase propagation, not a claim of a complete Erdős #151 proof.
