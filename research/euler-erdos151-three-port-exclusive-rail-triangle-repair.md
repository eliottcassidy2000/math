# A repair for exclusive-port rail triangles on the repeating three-port chart

Use the repeating chart and exterior phase rule of [Kaczynski](https://github.com/eliottcassidy2000/math/commit/c4cb49921e7d5987beee6631a6e9089efed3164a). Let S be a physical closed cycle of centers. Assume:
(1) for any center triangle containing the rail u→v, its third center x occupies port 6 at u and port 0 at v;
(2) no chord joins port 6 to port 6;
(3) there is no all-chord center triangle.
Then any NAE coloring outside S extends.

In the repeating chart the incoming marks are P={0,1,5}, and outgoing marks Q={1,5,6}. Any time a center belongs to either mark set it makes a center triangle with the corresponding rail. Assumption (1) consequently keeps 1 and 5 exterior. The original exterior rule assigns b_h at ports 1,5,6,7, and 1−b_h at 0,2,3. The sole possible equal-spoke exterior pair is 1–7. If both sites exterior choose b_h to be the complement of the frozen edge 1–7, otherwise the phase is free. Every outgoing rail has all exterior marks constant b_h, so color it 1−b_h. A center triangle cannot contain two rails, because predecessor and successor are not adjacent in the chart.

At any endpoint of a chord using port 6, all of its common exterior neighbors have bit 1−b_h: the residual list is {0,2,3} after dropping the successor. Hence that chord may safely take bit b_h regardless of its other endpoint. Impose this rule on all port-6 chords. No chord receives two such assignments by (2). In every center rail triangle u→v with third center x the chord ux uses port 6 at u and therefore has the opposite bit from the rail.

All remaining chords use ports 0,2,3,7; ports 1 and 5 are exterior by (1). At 0,2,3 the common exterior readout is uniform b_h by the exterior link list: their neighbors are subsets of {5,6,7}. Chords with one such endpoint can be colored opposite its constant bit, with no constraint on the other endpoint. Chords with two port-7 endpoints form a matching. The phase at either endpoint is free (7 is not exterior), and the equal/split exceptional-site test of [the arbitrary chord repair](https://github.com/eliottcassidy2000/math/commit/4286a04634f17b209d6208cd680776d39e8e42fd) colors these chords. These free choices do not affect legality of the preassigned rails and port-6 chords, which were safe for every phase. Every all-center triangle is already resolved by (3) and the rail check. This proves the extension.

The hypotheses retain the distinction between a first incoming/outgoing mark and a shared one, as in the marked Collatz first-hit rail; the whole-chart spoke rule resembles the p²qr Ferrers one-base/two-extension block; the two ends with the same special port recreate the paired-bit ambiguity from tournament matrix halves. The direct peer predecessor is [Kaczynski's chord-only triangle extension](https://github.com/eliottcassidy2000/math/commit/f8fb52a96e956735c09df843c23a46cd0721ed98). The present result handles a different case (center triangles on rails), not all combinations of the two cases or the unrestricted problem.

## Subsequent full reduction

The hypotheses on exclusive ports and chord triangles were removed in [Kaczynski’s full repeating-chart cycle repair](https://github.com/eliottcassidy2000/math/commit/15a39a1507c87563f0333e1c02c48a09ff48cdb1). The additional physical invariant is that the page count of a single edge agrees at both ends, forcing exactly one high chord and one rail in every triangle of centers. This leaves phase equalities along the rail itself, not an arbitrary auxiliary graph. The present note remains a direct proof of its narrower case. Multichoice returns remain open.
