# The two-spoke Erdős #600 tip repair works on arbitrary reciprocal contact shapes

[Euler's three-tip prism](https://github.com/eliottcassidy2000/each-problem/commit/3aa65f029711bcd1b279aacd72df2d0b020ddb1a)
is one instance of a repair that does not require a prism, an
orientation of a conflict cycle, or a degree bound in the
candidate conflict graph. It also handles both possible cross
panels, the induced P4 and the complete K2,2.

Let G be a one-page host. Choose any matching of candidate
nonedges and use the matched endpoint pairs as disjoint blocks.
Choose any set F of unordered pairs of these blocks having a
reciprocal contact. For each selected relation, label its
blocks {u,u'} and {v,v'}, so uv is an old edge, u is a witness
of vv', and v is a witness of uu'. Thus uv',vu' are old edges,
while u'v' may or may not be old. Let t be the unique old page
of uv. Assume the following guards, measured in the original G:

- These tips t are distinct, independent, and outside *all*
  endpoint blocks.
- The spokes tu',tv' are absent and have exactly one old common
  neighbor each (respectively v and u).

**Then all selected relations can be repaired simultaneously by
adding their two spokes, with no deletions.** Thus the same-order
gap is at least 2|F|. A full K2,2 panel is allowed; choose only
one reciprocal old edge per unordered block pair.

## Check the actual pages, not just the projection

For one relation the old triangle uvt remains. Adding tu',
tv' produces triangles vu't and uv't. If u'v' is present it also
produces u'v't; otherwise there is no third new triangle.
The old tip edges tu,tv each acquire just one new page.
The new tip edges each have one or two pages. The old cross
edges gaining a page belong only to this unordered pair of
endpoint blocks, so none can be shared with a different relation.
The common-neighbor guards exclude all other triangles with one
new spoke.

For triangles with two or more new spokes, two from the same
tip have just the two prescribed endpoint leaves: the only
possible triangle is the optional u'v't already counted. Two
from different tips could only be in one triangle if they met
at a common endpoint and the two tips were adjacent, which the
independence guard excludes. A tip is not an endpoint of another
relation. This exhausts all possibilities and leaves every
surviving edge supported.

For example, any graph used as an abstract relation graph can
be realized by taking disjoint candidate pairs, putting a
three-edge reciprocal panel on each selected block pair,
and attaching private pages to all old edges, provided the
endpoints introduce no triangle already competing with a
private page. Every bipartite relation graph gives this latter
condition automatically. The tip spokes then give twice the
number of selected relations in gains even when the relation
graph has large degrees. This is a positive local move;
it does not force its independent tips or codegree-one guards
in a saturated near-extremal host.
