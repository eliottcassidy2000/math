# The sharp scalar-probe rate at every odd edit radius

Let q named rows be equally distributed over colors (Z/mZ)^d, d≥2, m≥2. Suppose a known baseline is perturbed by nonzero transverse forms at at most 2s+1 distinct rows. A probe reads the full scalar difference at an edge; neither the result nor its proof applies to zero/nonzero flags. For fixed d,m,s and growing color multiplicity, the sharp leading number of probes per row is

    (d+1)/2 − 1/[2 T_s],       T_s=1+d+···+d^s.

The lower bound holds with **unrestricted star degrees** and also for deterministic adaptive detection. The upper bound uses balanced fixed packets plus O_(d,m,s)(1) remainder. For nine edits in dimension three this gives **483/242**, now without restricting the lower bound to basis-and-circuit banks. The small s=0,1 cases follow from the basis lower bound and [the sharp three-edit theorem](https://github.com/eliottcassidy2000/math/blob/8632eab5e25f87257f379616293ddcd7b37f38b3/research/additive_seam_three_edit_scalar_probe_rate_residue_rings_20261213.md); the argument below is for s≥2. Compare [Euler's seven-edit case](https://github.com/eliottcassidy2000/math/commit/2d1279ce8d70a5e9b443794cac149d342ab6a555) and [Weil's all-radii restricted lower bound](https://github.com/eliottcassidy2000/math/commit/0694abd28f0bdb37ee8728adb84a26d7917d3da2).

## Count response variables instead of routing a chosen sign

Choose a prime p dividing m. Any invisible edit over F_p lifts to Z/mZ by multiplying its form by m/p. Thus each star must have rank d over F_p, and each needs degree at least d. On a test subgraph H, assign one scalar variable to each edge, with the same or opposite sign at its ends as dictated by the orientation convention; its exterior edge values are zero. At a degree-D vertex the space of possible local responses has codimension D−d. If the number of edges in H exceeds the sum of these codimensions, a nonzero simultaneous response exists. Its active vertices give an invisible edit on at most |V(H)| rows. This test does not require the circuits to have nonzero coefficients on every arm.

Call degree-d vertices roots, degree-(d+1) vertices regular, and all others exceptional. Delete the exceptional vertices. In the remaining graph the balls of radius s about roots are disjoint trees. Indeed a path of length at most 2s between roots has more edges than local equations. An extra edge in a rooted ball gives a cycle with a path back to the root, on at most 2s+1 vertices, again with more edges than equations. Both are forbidden. A root ball would have T_s nodes, except for branches lost to exceptional neighbors at depths j=1,…,s. Each such missing branch costs T_(s−j) nodes.

## A uniform charge to exceptional degree

For an exceptional vertex v of degree d+1+e, collect its arms from the balls, with depths j measured as above. Any e+2 distinct arms whose depths sum to at most 2s would give an invisible edit. To verify this, take their union of paths to their roots, a forest with say h roots, and add v and the e+2 edges to it. If the forest has u vertices, there are u−h+e+2 edge variables but only u−h+e+1 local equations. Overlapping arms only decrease the total number of vertices, which is at most 1 plus the sum of depths. Thus no such arms exist.

Let T_i=0 for i<0. The sum of losses charged to v is at most e T_s, as follows.

- For d≥3,e≥2, or d=2,e≥3, even putting every arm at depth one gives (d+1+e)T_(s−1)≤eT_s.
- For d≥3,e=1, at most two arms are at depth one, since three such arms are forbidden. The loss is at most 2T_(s−1)+d T_(s−2)=3T_(s−1)−1≤T_s.
- For d=2,e=2, at most three arms are at depth one. The loss is at most 3T_(s−1)+2T_(s−2)≤2T_s.
- The one remaining case is d=2,e=1, with at most four arms. If all depths are at least two, the charge is at most 4T_(s−2)≤T_s. If the two smallest depths are 1,1, no further arm can lie within depth s, and 2T_(s−1)≤T_s. If they are 1,2 and s≥3, again no other arm can lie within depth s, since 1+2+s≤2s. At s=2 the charge is at most T₁+3T₀=6≤T₂. Otherwise there is a depth-one arm and the remaining depths are at least three, giving T_(s−1)+3T_(s−3)≤T_s.

Write l for the number of roots and E=Σ_v e over exceptional vertices. The disjoint balls now occupy at least T_s(l−E) rows, so l−E≤q/T_s. Total degree is (d+1)q−l+E. Dividing by two gives the lower bound. The all-zero transcript of a deterministic adaptive detector is a fixed bank with the same detection requirement.

## Attaining packets

Take the circuit consisting of a basis and its sum over Z/mZ; its unique relation has unit coefficients, and deleting a vector leaves a basis. Make d+1 rooted d-ary trees of depth s, one root for each missing circuit label. A regular vertex entered on label i sends its d outgoing edges on all other labels. The number of free ports of each label at depth s is the same by induction. Take two copies of the template and pair their free ports label by label across copies. The resulting root distance is at least 2s+1 edges, and each regular star sees the entire circuit.

Lift by color shifts along the labels and a finite regular permutation lift of girth greater than 2s+1, using the reduced-word construction in [Shannon's six-edit proof](https://github.com/eliottcassidy2000/math/commit/849cbea9a96bbecb827c490cef4909274e0f817f). The color lift gives the same number of rows of each color. A tested subset of at most 2s+1 vertices induces a forest. In an invisible subset each active circuit vertex must have at least two changed edges (a unit relation forbids a singleton), while a root must have at least one. Any nonempty such forest needs a path between two root leaves, at most 2s edges long. No such path exists. The fraction of roots is 1/T_s, so the construction attains the lower coefficient. A bounded balanced remainder can use a full graph, borrowing enough complete packets that each color has more than 2s+1 remaining copies; readings to unedited representatives then span all colors.

## Archive draws

- [Kikuchi/hypergraph Moore-bound bridge](https://github.com/eliottcassidy2000/math/commit/f9870965f45cc8d1ba386331a331f6fc47e60446): a short collision obstructs an injective expansion. Here roots are sparse and high-degree exceptions must pay for the branches they remove.
- [Folded-staircase blue metagraph](https://github.com/eliottcassidy2000/math/commit/3d84da02433d9f3d3a62efc0e3e4d005be5a0562): a quotient can shorten cycles, whereas the labeled lift used here removes short cycles while retaining local directions.
- [Apex multi-axis census](https://github.com/eliottcassidy2000/math/commit/4037304e1682f53eb70b439714dfe3322b074eca): degree, size and odd girth are separate observables. The proof here couples them only through the explicit response-equation test; it does not settle a Moore-graph, Pollock, or coloring conjecture.
