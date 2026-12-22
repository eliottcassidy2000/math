# Erdős 151: K2,3 cluster rigidity and a third-connector tariff

2026-12-22. Work only in the existing fully pinched simple triangle-free cubic module graph of the degree-nine reduction after the five-page elimination. Combine [Hardy's named-center charge](https://github.com/eliottcassidy2000/math/commit/d8922dd8bec0194339c9df142d6ad6e2c3980835), [Kaczynski's compulsory pentagon contact](https://github.com/eliottcassidy2000/math/commit/c6e2b550c7ea28a0d2f3350a328fc79e33a04624) and [Shannon's local two-unit deficit](https://github.com/eliottcassidy2000/math/commit/48776effc522bf8ae8f0f7e9d431fb903a8abee5). This is an all-order analytic refinement, not the unrestricted conjecture.

Use Hardy's N,S,T,c,D,I,J,Y and delta=2S+5T-N. Write R=I-J, the repeat pentagon incidences on square sites, and Z for square-free vertices on exactly one pentagon. The new bound is

  Z <= min(J,2R) + min(floor(D/3),floor(R/2)) + 2R + 3Y.

Consequently

  5T <= I + 2R + 5Y + min(J,2R) + min(floor(D/3),floor(R/2)).

In particular N-N_Q <= 4(R+Y)+min(floor(D/3),floor(R/2)). If pentagons are vertex-disjoint, every vertex must lie on a square. With the current local two-unit theorem the uniform slack bound is 5T <= 5 delta - (11/3)D. The new information above the combined Shannon/Hardy result is the precise smaller receiver bank and dependence on repeated square incidences.

## 1. A K2,3 path of two squares actually determines its entire cluster

A square-covered vertex with an exterior connector and more than one square must have exactly two incident square edges. Its two neighbors are common to three distinct vertices, yielding a K2,3 subgraph. (Cubic degree bounds the number of squares through that port exactly by two.)

The entire square-connected union containing a K2,3 is one of K2,3, K3,3 minus an edge, or K3,3. Proof: both hubs of K2,3 are saturated, its three leaves have one free port apiece. Every new square sharing a vertex shares an edge by cubic degree. A square adding new vertices must attach at two free ports. Two new vertices would require an existing edge between ports, but the leaves are independent. One new vertex must connect two leaves via their free edges, giving K3,3 minus one edge; a zero-vertex addition is impossible because two leaves cannot be joined (triangle). In the K3,3-minus-edge patch only two free ports remain, in opposite bipartition classes and not adjacent. No second new vertex pair can attach along an existing port edge, and no single vertex can attach across a length-two path between opposite colors. Only the missing edge can close the cluster, giving K3,3. This includes squares already contained in the patch and allows arbitrary exterior connections that do not generate new squares. The closed K3,3 has no exterior connectors.

Any pentagon touching a K2,3 proper cluster must enter and leave through two distinct leaves. It cannot use all three ports, since a cycle crosses a cut evenly. The internal path between its two leaves has even length; the exterior portion has length at least two, so the internal path has length two (a length-four path would leave only one exterior edge). Replacing the hub by the other hub creates a second pentagon: the other hub lies inside the cluster but outside this internal path. Both leaves have repeated pentagon membership. The compulsory cluster-contact theorem therefore spends at least two units of R on each K2,3 cluster and consumes at least two of its three exterior ports. Its slack is D_K=2*3+2-5=3. At most ONE connector from a vertex of this cluster off all pentagons remains. A K3,3-minus-edge cluster has just two exterior ports; any contacting pentagon must use both, since the cluster itself is bipartite. Hence there are no off-pentagon ports. It follows that the total number of multiply-square off-pentagon receivers is at most min(floor(D/3),floor(R/2)). This improves the previous D bound using actual pentagon consumption, not just the square intersection forest.

## 2. Even the square-and-pentagon receiver bank costs overlap

Suppose V is square-free on exactly one pentagon P. Its third connector i=VU lies on no square or pentagon, and its unique extra center is the opposite edge of P (Hardy's lemma). If U is square-covered and belongs to a pentagon Q, then Q uses both of U's square edges, because i is not on any pentagon and U has degree three. Let a,b be U's other neighbors; they are square-covered. Some square uses the path a-U-b, with fourth vertex U'. The pentagon Q cannot already contain U': in a triangle-free graph a five-cycle is induced, and the only common neighbor of a,b inside that cycle is U. Replacing a-U-b by a-U'-b gives a second pentagon. Thus both a,b have repeat pentagon membership.

For every such receiver U choose one Q and charge two named incidences (a,Q),(b,Q). Each pair (w,Q) is charged at most twice, by its two neighboring positions on Q. Distinct source vertices V cannot share U, since U has at least two square edges. The number of receivers is therefore at most the number of repeated square-site incidences, <=2R (a multiplicity p>=2 satisfies p<=2(p-1)), and also <=J. This sharper min bound matters when the number of named contacts is large but their repeat mass is small.

## 3. Complete budget

For U square-covered off pentagons the two ordinary low returns must lie on different squares by Hardy's opposite-phase obstruction. The previous K2,3 analysis bounds this receiver class. If U is square-free on multiple pentagons, it has at most one connector not on a pentagon, so these targets cost at most Y. If U is square-free on a unique pentagon, the two sources form a paired third connector and their opposite edges coincide. Hardy's two-incidence charge bounds those paired vertices by 2(R+Y). Add the four disjoint classes to get the displayed Z inequality. The nonsquare repeat vertices are at most Y, so N-N_Q<=Z+Y. The pentagon incidence budget is 5T<=I+Z+2Y, proving the two bounds.

For the uniform corollary relax min(J,2R)<=J and min(floor(D/3),floor(R/2))<=D/3. Hardy's contact inequality I+J>=6c gives
  5T <= D/3+3I-J+5Y <= D/3+4I-6c+5Y
      = 4 delta+2c+Y-11D/3 <= 5 delta-11D/3,
using Shannon's delta>=2c+Y. The separate R,Y terms remain more informative when overlap is sparse. No conclusion of impossibility for all mixed components is claimed.

## Three archive crosswalks

* [July Lonely Runner exact real interval cut/clip commutation](https://github.com/eliottcassidy2000/math/commit/a0725815265008c6818a8161d048db37edf44dff): perform the exact local removal before charging what's left, rather than subtracting a gross upper bound twice.
* [July crossing/LRC landscape degree gap](https://github.com/eliottcassidy2000/math/commit/87279dc3e8691d4557788055256ee3916cb36d5a): the same underlying object can have a quadratic and a cubic shadow with different invisible directions. Here square-volume shadow D and pentagon repeat shadow R both constrain the same port, and their minimum is observable.
* [November disjoint module reversal isolation and quartic audit](https://github.com/eliottcassidy2000/math/commit/b6135263ba67ee2908df7625c67a88a3df8fbe03): the named local response, rather than the total, distinguishes an overlap. Here the replacement pentagon is a literal witness, with its two neighboring repeat incidences.

Next: use the actual degree-two boundary graph of K2,3, its one remaining free port, and the reciprocal extra center to test whether even that final off-pentagon receiver is possible.
