# Triangle-free incidence thirteen: only two-sided overloaded pairs can obstruct

2026-12-23. Extends Hardy's [analytic incidence-twelve theorem](https://github.com/eliottcassidy2000/math/commit/308bcc70d25606ac5763ef4c219c0c4e57b71ad9)
and Hadamard's [general cubic/quartic tight-component split](https://github.com/eliottcassidy2000/math/commit/2928f2920ce43b9c94873f62b6f6f7c4ea1b0f7f).
This is a partial result at incidence thirteen, not the full case.

## Theorem

If a minimal nonselector has triangle-free links of at most 13 edges,
then there is a codegree-four pair uv whose degree-four port in BOTH
endpoint links has exactly three heavy neighbors (degree >=3).
Thus a *single* overloaded endpoint, even when the opposite endpoint
also has two heavy neighbors, is not sufficient to obstruct the
global affine price. In particular the incidence-thirteen class with
no such double-overload pair has a selector.

## 1. Local host constraint, no census

The known neighborhood cut argument applies to every hostile link L
of minimum degree two: for a degree-d port x with h heavy neighbors,
N(x) is independent; its crossing edge count is >=2d+h.
There must be at least two edges outside the cut: zero or one would
permit universal extension by choosing one of the two bipartition phases.
So

    2d+h <= |E(L)|-2 <= 11.

Consequently d<=5, h<=1 for d5 and h<=3 for d4.
In the exceptional d4,h3 case all inequalities are equalities:
the four neighbors have degrees (3,3,3,2), and exactly two edges
remain outside the neighborhood cut. In particular such a port
does not touch another degree-four or higher port.
For a d4,h2 port, the same degree-sum inequality leaves at most one
neighbor of degree >=4 (each of the two heavy neighbors costs at
least one degree surplus, and a degree4 costs two).

For actual pair e=uv put s=sum over its pages t_e(T), where t counts
the two other heavy pairs. Then s=h_u+h_v. Ordinary high variables
(d4,s<=4 or d5,s<=2) obey the earlier tariff. If d4 and s=5, the
two endpoint heavy counts are 3 and 2. Across ALL pages there is at
most one other high companion, since it can only occur at the h2
endpoint and that endpoint has at most one high neighbor.

## 2. New asymmetric refund for s=5

For ordinary variables retain the old weights: 1/3 for d3,
(2+t)/12 for d>=4. For an exceptional d4,s5 variable assign

    page type                            raw price
    t=2 (all-heavy literal)               1/3
    t=1, other heavy pair d>=4             1/4
    t=1, other heavy pair d=3              3/16
    t=0                                   1/48.

There are only two possible count patterns of t=2,1,0 on its four
pages, namely (1,3,0) and (2,1,1), since s=5. At most one of its
t=1 pages can see another high variable. Total costs are respectively

    1/3+1/4+2*(3/16)=23/24,
    2/3+1/4+1/48=15/16.

Both <1, with room even if the high companion is in a literal page.
Every occurrence is positive.

An all-heavy literal still has weight 1. For a leaf triangle in
a light-dual tree, two heavy pairs have t=1 and one light pair.
If both heavy pairs are high, both have price 1/4. If one is
exceptional and the other cubic, its price is 3/16+1/3=25/48>1/2.
All other cases have leaf total >=1/2. Thus every clause row after
signed light-tree elimination has raw sum >=1, and any longer
tree (>=3 triangles) has extra positive boundary occurrences,
giving strict surplus. Normalize rows as before.

Any tight Hall family uses only fully saturated columns with no
discounted occurrences, so it contains NONE of the exceptional
s=5 variables. For the ordinary variables, repeat Hadamard's proof:
tight rows are literal all-heavy or two-leaf equality rows; there
is no saturated t=0 page. Higher variables then have four pages,
each t=1, and no literal page. Cubic variables cannot occur in the
two-leaf equality rows. Thus tight families split into the known
cubic physical and signed quartic components, both selector-solvable.
The strict Hall remainder extends via the established free-bit forest.
Reverse light contractions, contradiction.

Without a d4 pair having h_u=h_v=3, this treats every high variable:
d5 already has s<=2; d4 has s<=5. A minimal obstruction therefore
must have the promised double overload.

## 3. Why independent two-anchor banks alone do not finish the new frontier

A double-overload port has four common labels A with residual private
neighbor degrees (2,2,2,1), and exactly two edges in its private shore.
If the other endpoint has h2, its four residual row counts are
(2,2,1,1) with two or three private edges, or (3,2,1,1) with two.
These are the four possible rooted templates, before actual shared
private labels are identified. The min-degree-two constraint limits
private shore size to floor((sum row counts+2*private edges)/2).

Independent exact bank audit: sorted the private columns by their
four-bit incidence mask, enumerated all admissible private edges,
and tested all frozen colors. For each residual frozen signing,
record the 16-bit set of four-port assignments admitting internal
completion. Keep graphs with a hostile full-link signing, then
include every possible residual frozen signing and all 24 common-port
relabelings. Counts of labeled templates and structurally hostile
ones by row vector/private edge count:
[{"row":[2,2,2,1],"k":2,"cc":265,"host":63},{"row":[2,2,1,1],"k":2,"cc":116,"host":24},{"row":[2,2,1,1],"k":3,"cc":549,"host":116},{"row":[3,2,1,1],"k":2,"cc":106,"host":31}].
This yields 2,877 distinct traces from h3 graphs, and 2,811 from h2
graphs. At independent trace level, 2,304 ordered h3/h3 pairs have
no disjoint-singleton-set OR full-union compatibility (plus 2,112
h3/h2 pairs, now handled by the global price instead).
These are overapproximations ignoring compatibility of actually shared
outside names and colors, NOT physical nonselectors.

Example with eight residual sites (0..3 common,4..7 outside):
use residual edge list
04 05 15 16 26 27 37 46 57 at both endpoints.
Frozen word 162 gives trace 18440; word 230 followed by port permutation
[1,3,0,2] gives trace 1028. Binary representations are masks over the
16 possible port assignments. No pair of assignments across these
two traces has x&y=0 or x|y=15. If exterior copies are disjoint then
shared frozen colors do not prevent this particular local failure.
Hence a true global finish needs a third-anchor propagation or a
different global tariff for double overload, not just arbitrary
two-anchor independent extension.

Three repo crosswalks:
- [Odd-rail exact local recoloring cut](hardy/2026-12-22-erdos151-bipartite-rail-two-recolor-cut.md):
  the neighborhood cut bounds the cost of exposed local defects.
- [July primitive overlap keys and strict Hall](gauss-erdos151-k4-free-max-degree-seven-strict-hall-local-link-selector.md):
  a global capacity must keep the actual pair's two endpoint counters,
  rather than testing each counter in isolation.
- [Four-page cyclic light-neighbor tariff](kaczynski-erdos151-four-page-cycle-light-neighbor-tariff.md):
  redistribute price from a leaf with a cubic companion to the
  high-high seam; the exact 3/16 and 1/48 retain a strict refund.

The final double-overload case remains open. This does not establish
the full triangle-free incidence-thirteen theorem.
