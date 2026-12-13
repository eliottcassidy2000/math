# The independent Erdős #600 palette has a mixed link budget

[Euler's independent-layer boundary model](https://github.com/eliottcassidy2000/each-problem/commit/ea46c6f849b9348153405b057dc84e0ac063ef3e)
keeps each tip's induced matching as a named boundary, but does not
constrain it relative to the marked root. Combine it with
[the spoke and paid graft](https://github.com/eliottcassidy2000/math/commit/da3f19b3d10b18fd13125c149616480c621985bf).
This yields a necessary mixed second-moment budget that also applies
when the palette graph has no internal edges at all.

Let G be an n-vertex graph in which each edge has one page. Write
g=F₂(n)−e(G). Fix x and W⊂N(x), and an independent set I of nonneighbors
of x whose common neighbors with x all lie in W. Let G₀ result from
deleting the complete x-triangles containing xw for w∈W. Let A=N_G₀(x),
and write L=g+3|W|. The graph G₀ still has one page on every edge;
no link of a tip i∈I has changed. For each y let d_I(y) and d_A(y)
be its neighbor counts into I and A in G₀. Then

    Σ_y d_I(y)d_A(y) ≥ 3 Σ_{i∈I} d_G(i)/2 − (105/4)L |I|.

More locally, each tip i has at most (35/4)L link edges meeting
at most two of the root-link pairs by cross contacts. Thus nearly
all of a large link has at least three distinct marks in the root
link outside the original palette. This is an extremality requirement,
not true of an arbitrary induced-matching decomposition.

## Switch with nonadjacent centers

For one tip i, the root and tip in G₀ are nonadjacent with disjoint
supports. There is no central triangle clearance cost. Each cross
panel between a donor pair of the i-link and a recipient pair of the
root link is a matching on endpoints: an endpoint seeing both
opposite endpoints would give the opposite edge a second page.

Take a maximal disjoint family of nonempty recipient sets from
donors of cross degree at most two. A single new x-spoke on each
selected donor yields one or two pages and no old edge is given
two extra pages, so this family has size at most L. Let D be the union
of its recipient sets, of size at most 2L. Every positive-contact
low-degree donor meets D. Paying to delete the triangles on D
clears all but at most one contact for each of these donors.
Let Z count donors with no residual contacts (including originally
isolated donors), and let X be the distinct outside pairs hit by
the remaining donors. Move both endpoints of every donor counted
by Z and one representative for each pair in X. The residual pair
contacts make a matching, so both added spokes per donor get their
donor-edge page, and at most one other page each. This gives
2(Z+|X|)≤L+3|D|. Paying D∪X permits moving all b low-degree donors,
so 2b≤L+3(|D|+|X|)≤(35/2)L. These are alternative same-order repairs,
not simultaneous operations for all tips.

## Sum the marks without losing their multiplicities

For each tip i, the root-link and donor-link cross edges are counted
by Σ_{y∈N(i)} d_A(y). Each donor meeting at least three recipient
pairs contributes at least three distinct cross edges to this sum.
Now sum over the named tips. A vertex y is counted exactly d_I(y)
times, which proves the stated mixed moment bound.

There is also a cap-one constraint on the same channels: for every
y≠x, the sets N(y)∩I and N(y)∩A are disjoint and their union is
independent. The I part is independent by assumption. An edge in
the A part would take a second page at y in addition to its page at x.
A cross edge is excluded by the palette definition and A∩W=∅.
Therefore that union picks at most one endpoint per pair in the
link of y, i.e. d_I(y)+d_A(y)≤d_G₀(y)/2. At y=x the product is zero.
In particular for B={y : d_I(y)d_A(y)>0},

    Σ_{y∈B} d_G₀(y)^2 ≥ 24 Σ_{i∈I} d_G(i) − 420 L |I|.

Small palette size alone does not bound this ambient sum. The proof
gives a concrete condition on the outside support that was absent
from the bare induced-matching decomposition. It does not settle #600.

## A Hall budget keeps the foreign marks distinct

For any collection S of donor pairs at one tip, pay all the recipient
pairs N(S) touched by its cross contacts and then move every pair of S.
The same argument yields 2|S|≤L+3|N(S)|. Equivalently, give every donor
two labeled slots and every recipient three. All but at most L donor
slots can be matched to distinct recipient slots along actual contacts.
To check the equivalence, the biggest Hall deficit for a set of slots
with supported donor set S is attained by taking both slots for every
donor in S; it is then 2|S|−3|N(S)|. This proves a marked capacity
allocation rather than only a multiplicity total. In particular a
tip of degree d meets at least (d−L)/3 distinct root pairs. These
recipient pairs really are outside the original witness palette.
