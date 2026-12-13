# Exact indistinguishability counts for tree score laws with arbitrary signed ports

Fix the named vertices of a hidden tree, and orient each edge independently and fairly. At each selected port observe the directed net score, and elsewhere its square. The observation is the **exact joint law**, not samples. The tree is the comparison skeleton, not a tournament. This generalizes [the all-leaves port result](https://github.com/eliottcassidy2000/math/blob/4a6aea924908bd19fb87056be4cb81c0e8292c76/research/tree_comparison_port_score_law_factorial_fibers_20261213.md) and complements [the adaptive cycle result](https://github.com/eliottcassidy2000/math/blob/aaf281043775a20a58ab41f9228e61ec9aca9c2d/research/heraclitus_squared_score_cycle_signed_port_threshold_20261213.md).

**Complete dictionary.** Two trees have the same observed law if and only if they have the same named degrees and, for every pair of ports, the same named vertex set of the unique path between them. In particular all off-core information is invisible except for degree budgets. The *core* C is the union of port-to-port paths; for a single port take that singleton, and for no ports one may choose any named vertex as the artificial root C.

In the core, make every port and every core branching vertex an anchor, and let m_e be the number of interior names on each chain between adjacent anchors. Put U=V∖C, m=|U|, r_v=d_v−deg_C(v) for v in C, and R=∑_(v∈C)r_v. The exact number of labeled trees with the observed law is

    (∏_e m_e!) · [ R (m−1)! / ( ∏_(u∈U)(d_u−1)! · ∏_(v∈C)r_v! ) ],  if m≥1,

with the bracket replaced by 1 if m=0. For example two interchangeable interior names on the core and four outside names of degrees 2,2,1,1 with one attachment at each of two specified core sites give 2!·12=24 trees. The formula includes the leaf-marked case and the no-port degree-profile case.

## Necessity and sufficiency of the dictionary

For a vertex v of known ordinary degree d, let e_j be the jth elementary symmetric polynomial in its d outward signs. The generating function (1+t)^((d+S)/2)(1−t)^((d−S)/2) expresses these as polynomials in signed net score S. They form a basis of functions of S by their distinct polynomial degrees, and the even ones form a basis of functions of S². The ordinary degree can itself be recovered from E S²=d. In a product of the probes, the surviving terms correspond to edge subsets having the chosen degrees at the named vertices, with factor −1 per used edge.

To recover P(p,q), probe degree one at ports p,q and degree two on any proposed set of interior vertices, degree zero elsewhere. In a tree the only possible such support is the whole unique p–q path. The moment is nonzero precisely for its actual interior set.

Conversely, for a prescribed even-cardinality set B of odd-degree ports there is exactly one edge subset in a tree whose odd-degree vertices are B. An edge is selected if one side of its deletion contains an odd number of B; equivalently it is the symmetric difference of paths joining any pairing of B. At each vertex v, its degree in this selected subset is the number of components of T−v that contain an odd number of B. The partition of ports other than v into components of T−v is readable from the path sets: p and q are together exactly if v is not on their path. Components without ports contribute nothing. Thus every probe moment is determined by the proposed dictionary, establishing equality of the laws. This argument also covers zero or one port, when there is no nonempty even B.

## Counting the fiber

A core branch vertex is the unique median of some three ports: their three paths intersect there. For distinct anchors x,y, the intersection of all port paths containing both x and y is exactly their x–y path. To avoid an extra vertex beyond an endpoint, either stop at the endpoint if it is a port or choose one of the at least two off-path branches there that does not contain the extra vertex. An extra vertex off the middle of the path is automatically avoided. Thus all adjacent-anchor chains and their sets of interior names are determined. Permuting interiors within a chain preserves the path dictionary and leaves each core label's core degree unchanged. There are exactly ∏m_e! choices, counted without a factor of two because chain endpoints are distinct named anchors.

For fixed core, collapse it to one new root. Every compatible outside attachment becomes a tree on U plus this root, with degrees d_u on U and total root degree R. By the Prüfer code there are (m−1)!/[(R−1)!∏(d_u−1)!] labeled choices. Give the R distinct root neighbors attachment labels in C with prescribed multiplicities r_v. This is R!/∏r_v! choices. Expanding the core back is inverse to this construction. Their product gives the second factor. If m≥1 then R≥1 for any genuine profile. The m=0 case just has no attachments.

**Boundary.** Recovering the data assumes exact named joint score laws; near reconstruction from finite samples, and optimal adaptive port choice over arbitrary hidden trees, are distinct problems.
