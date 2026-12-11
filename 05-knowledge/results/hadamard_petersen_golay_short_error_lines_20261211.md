# The 243 short errors split into 81 three-way lines

December 11, 2026. Continue [the thirteen comparison planes](hadamard_petersen_thirteen_comparison_planes_golay_20261211.md) and [the seam-valued perfect decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1796948308796669). The structure of the short errors is common to every plane. It gives an exact collision law for all nine non-Golay choices and a one-trit repair.

Use the same four-dimensional core \(W\) and orthonormal quotient \(Q=W^\perp/W=\langle e_*,u,v\rangle\) over \(\mathbb F_3\). Let \(\mathcal E\) consist of all ambient words of weight at most two in the 11 marked coordinates; \(|\mathcal E|=243\).

**Theorem.** Each of the 81 fibers of \(\mathcal E\) over the coarse syndrome space \(\mathbb F_3^{11}/W^\perp\) has three members. Modulo \(W\), they form an affine line in one coordinate direction of \(Q\). The direction counts for \(e_*,u,v\) are precisely \(21,30,30\).

Given any comparison plane with normal \(n=(n_0,n_1,n_2)\), put
\[
 F(n)=21[\,n_0=0\,]+30[\,n_1=0\,]+30[\,n_2=0\,].
\]
Its full 243-entry syndrome space has \(F(n)\) syndromes with three errors of weight at most two, \(2F(n)\) syndromes with none, and \(243-3F(n)\) syndromes with exactly one. There are **no double collisions**. On any chart with collisions, one additional ternary linear reading suffices to disambiguate every short error, and one trit is necessary for exact recovery. A Golay chart has \(F(n)=0\) and needs no additional reading.

## Why the three points form a coordinate line

Pick one of the four punctured Golay codes \(C\), all of which contain \(W\) and lie in \(W^\perp\). Since \(C\) has distance five and codimension five, the 243 short errors give every coset exactly once. Each coarse coset modulo \(W^\perp\) therefore has three short errors. Any difference between two is in \(W^\perp\) but not in \(W\), since \(W\subseteq C\) has no nonzero word of weight at most four.

For every Golay normal, the pairing of this difference with the normal is nonzero, otherwise two short errors would coincide in that Golay code's quotient. The four normals are exactly the lines with all three coordinates nonzero. A vector in \(\mathbb F_3^3\) pairing nontrivially with all of them must have precisely one nonzero coordinate: with two, choose the signs to cancel; with three, choose the signs to make all three summands equal. So each pair difference is along a coordinate axis. If two such differences from one point used different coordinate axes, their mutual difference would use two. Thus each triple is one affine coordinate line.

## Count the two duad directions by ordinary graphs on five labels

A lower-coordinate word is in \(W^\perp\) exactly when its signed incidence sums at the five labels are all equal. Any nonzero such word of weight four can be expressed as the difference of two weight-two errors with disjoint supports, in six ordered ways. The difference has no extra-mark entry, so it projects along \(u\) or \(v\), and not to zero.

If one label is unused, all incidence sums vanish. There can be no degree-one vertex, so the four edges are an alternating 4-cycle. There are \(5\cdot3=15\) such cycles in \(K_5\), each with two signings. Their total signed sum is zero, so they project along \(v\).

If all five labels are used, the common incidence sum cannot be zero, since four edges have total degree eight. If the support is connected it is a tree; no leaf can touch a degree-two vertex, because the edge at that leaf already supplies the full sum, making the second edge at its neighbor zero. Among trees on five vertices this leaves only the five stars, each with two signings. The only disconnected possibility is a triangle plus an isolated edge, with ten choices and two signings each: all triangle edges carry the negative of the edge sign. These give 30 words in total; their nonzero signed sums make them project along \(u\).

Conversely the six ordered pairs of errors on any line in direction \(u\) or \(v\) all give lower-coordinate words of weight four. To see this, the zero or a single duad error already belongs to a fiber formed by adding the three possible extra-mark errors; that fiber is of direction \(e_*\). Therefore short errors on a \(u\)- or \(v\)-line all have weight two. An \(e_*\)-entry with nonzero value would put that error in one of the previous fibers, so these errors have none. Their difference cannot have weight at most three, by the short-support incidence argument in the plane classification. Thus the respective 30 lower four-words, each with six ordered decompositions, give exactly 30 lines of each kind. The other \(81-60=21\) lines are in direction \(e_*\).

Finally a plane normal either separates all three points of a coordinate line or collapses all of them, according as its corresponding coordinate is nonzero or zero. This gives the full syndrome histogram. To repair, add any independent reading whose normal has a nonzero coordinate in each collapsed direction (a Golay normal works uniformly); the readings are defined on the same coarse cell and can be extended to linear functionals on the ambient space. A collapsed line has three possible short errors, so no binary report can universally replace this one trit.
