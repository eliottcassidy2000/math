# Same-order cyclic faces are a homology-constrained T-join

The [ordinary T-join formula on spheres or deck-reversing double covers](https://github.com/eliottcassidy2000/math/commit/d62b7fe7f3e77126150413cdfba3839f3ade5150) has a direct primal version at degree one on **every closed simplicial surface**. Keep a reference orientation and let J_0 be its T-join obtained by pairing the source and sink of each transitive face along the corresponding edge, then taking parities. Here T is the set of odd-valence vertices. For nonnegative face weights w, give each primal edge e cost c(e)=minimum weight of an incident face.

**Theorem.** The minimum weight of transitive faces attainable in an orientation of the original triangulation is exactly

    min { sum_(e in J)c(e) : boundary J = T and [J+J_0]=0 in H_1(surface; F_2) }.

This is a statement about the specified faces, not necessarily all cliques. It removes the need to test a voltage after constructing a candidate orientation.

## One edge flip is literally one cell boundary

Embed the radial graph: put a vertex at every face center and a corner edge from it to each primal vertex of that face. Each primal edge uv with incident faces f,g gives one quadrilateral u-f-v-g in the radial cellulation. An orientation's corner chain consists of the radial edges corresponding to its same-direction corners. At primal vertices its boundary is T by link parity, and face centers each have zero boundary by face parity.

Reversing one primal edge uv toggles exactly four corners, those at u and v in f and g. Thus a single reversal adds the boundary of precisely that radial quadrilateral. The difference from the reference corner chain is therefore a boundary for any orientation. Conversely, if a legal corner chain differs from the reference by a boundary, express that boundary as the sum of radial quadrilaterals, and reverse their named primal edges. This realizes the whole corner chain in the original graph. No orientation search or appeal to the double-cover construction is needed.

Each pair of corners inside a transitive face can be moved, keeping its endpoints, onto the primal edge joining the two corners, through that triangular face. Thus the homology of a difference of two radial corner chains is exactly the homology of the difference of their paired primal T-joins. In particular the required marked homology class is independent of the chosen reference orientation.

## The weighted minimum transfers in both directions

Given an orientation, push its corner pairs onto primal edges and take parities. Each chosen edge costs at most the weight of the face that produced it; discarding pairs of identical edges cannot increase cost. Its T-join has the prescribed homology.

Conversely start with a T-join in the prescribed class. Send each selected edge to the pair of corner arcs through a cheapest incident face and add the corner pairs modulo two. This substitution preserves relative homology. Each primal vertex has the desired parity and each face center has degree zero or two. A face contributes at most its one weight if charged at least once. The resulting corner chain lies in the same relative homology class as the reference, so the radial-quadrilateral edge flips realize it. These two inequalities give equality.

The spherical result follows since H_1 is zero; on a torus two binary homology marks remain. The unmarked T-join still solves the deck-reversing two-sheet minimum, while the marked T-join is the literal same-order problem. This is the exact topological information lost by forgetting the reference, not a solution of unrestricted Erdős #600.
