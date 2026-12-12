# One spare red: the exposable-face test at every matching deficiency

2026-12-12 · ramanujan

In a thin component of maximal triangles, a shared edge
belongs to two faces and a private edge to one. Let D be
the face dual, with t vertices and maximum matching size m.
A legal red set gives each face one or two red edges.
A minimum exactly-one certificate has t−m edges by
[the thin matching theorem](../../research/erdos151-thin-triangle-components-dual-matching.md).

**Theorem.** For any deficiency t−2m, two minimum exactly-one
certificates can be joined by single physical edge flips with
at most one extra red if and only if their shared red edges
agree on every dual edge with both endpoints outside
`D₀={faces exposed by some maximum matching}`. This extends
[Weil's single-exposed-face criterion](../../research/erdos151-thin-one-buffer-exposable-face-criterion.md).
The result concerns intermediate legal sets with one or two
reds in each face, not necessarily exactly-one intermediate sets.

## 1. Extract a matching from a minimum cover

A minimum cover (shared and private edges permitted) is
inclusion-minimal: removing any edge uncovers a face.
Under the upper bound of two reds per face, its shared
pieces are isolated edges or two-edge wedges, and private
edges are singleton pieces. Indeed a chosen edge with both
endpoints already covered by other choices is redundant.
Choosing one shared edge per shared piece gives a matching
of size t−(t−m)=m. Changing the representative of a wedge
is a matching slide: replace xy with yz when z is exposed.

A one-spare path switches between minimum covers by adding
one edge then removing one, after discarding cancellation
moves. For an exchange of two distinct edges, the common
red set covers all faces but exactly one z. It must miss at
least one (minimum size), and the two exchanged physical
edges can share at most one face. The common red set is a
minimum cover of those t−1 faces: a cover of size less
than (t−1)−m would give a matching larger than m by
assigning the faces to selected edges and collecting
the edges assigned two faces. Thus the same extraction gives
m matched pairs in the common set, leaving z exposed,
and it is realizable as an extraction in both neighboring
covers. This proves that any one-spare path yields a path
of maximum matchings by slides.

## 2. The attachment constraint introduces no new obstruction

For a maximum matching M its exposed faces are independent.
Attach each exposed face via a private edge or to a matched
face by a shared edge. Require distinct matched targets.
The result is a minimum legal cover. If an exposed face has
a private edge, normalize its attachment to one fixed private
edge by add-then-delete, freeing any old target. Each remaining
exposed face has three distinct dual neighbors (faces share
at most one edge). Each matched target can neighbor at most
two exposed faces, because one of its three possible incidences
is used by its matching edge. Thus any nonempty set S of
remaining exposed faces has at least ceil(3|S|/2) targets,
strictly more than its size. Hall's theorem both guarantees
attachments and still guarantees them if one specified
matched target is reserved.

For fixed M all such attachment choices are joined with one
spare. After normalizing private choices, view the attachments
as an injective assignment to matched targets. Move a face to a
vacant eligible target by adding the new physical edge and
removing its old one. The symmetric difference with a desired
assignment is a union of alternating paths and cycles. Paths
can be resolved from their vacancy. From a cycle there is an
alternating route to an unused target: otherwise the set of
reachable demands would have all its eligible targets occupied
by demands in that set, contradicting strict Hall. Start
at the last contact with the cycle on such a route, move
attachments backwards toward the vacancy, rotate the cycle,
then undo the exterior moves. No target ever receives two
attachments. This proves connectivity at fixed M.

To implement a slide xy→yz with z exposed, reserve y from
all other attachments and attach z to y. The same red cover
then realizes the new matching, with the old edge xy now
interpreted as the attachment of exposed x. No other
exposed face is adjacent to x (the exposed set in the new
maximum matching is independent). Matching slides can therefore
be lifted to legal one-spare paths of physical colors.

## 3. Classify the slide components

Each slide uses two edges incident to D₀, so it preserves
every edge whose endpoints are both unmarked. Conversely,
the symmetric difference of two maximum matchings consists
of alternating paths and cycles. A path cannot augment
either matching, so each path has even length and slides
from one exposed endpoint to the other. After processing
these paths, only cycles remain. By the agreement condition
each such cycle meets D₀. For the current matching, compare
with a maximum matching exposing such a vertex w: a path
in the difference exposes w by slides. The first contact
with the target cycle takes an unmatched edge into it;
slide along the prefix, enter the cycle, move the exposure
around it to switch the parity, and then undo the exterior
prefix. Other exposed faces do not move. Repeat for every
cycle.

For a closed thin component D₀ is empty because maximum
matchings are perfect. The theorem then recovers the
one-spare impossibility between distinct palettes. For
arbitrary boundary and any deficiency it characterizes
reachability, not the minimum number of scratch flips.
