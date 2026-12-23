# Incidence thirteen: tight mismatched circuits cannot be frustrated

> **Correction, 11:54 UTC:** the tight-hot-rail interior contradiction in Section 2 is independent of parked-run length, but Section 3 wrongly assumed no two adjacent parked triangles. They can have disjoint high edges while sharing a light edge (Hardy's [two-strand cutoff](https://github.com/eliottcassidy2000/math/commit/434339bd982c2f69f47879b3068e30f3738a66c8)). Thus the universal direct-two-face/consistent-sign inference and the unconditional virtual Pasch claim are withdrawn. Section 4's Pasch veto holds for the stated direct two-face virtual path geometry, not for longer parked-row paths. Fermat independently closed the full physical triangle-free incidence-13 theorem by tight propagation ([proof](https://github.com/eliottcassidy2000/math/commit/0687a42b207936ce27068d861e030a990da86662)), without needing either shortcut. The conditional path argument and rail-interior veto remain useful for the next rung.


2026-12-23. Combines Hardy's [unique hot rail interior](https://github.com/eliottcassidy2000/math/commit/260edbabbc97792261185246e8f7b378873f56f2),
Weil's [mismatch-cycle and OR reduction](https://github.com/eliottcassidy2000/math/commit/244d522472930eb45446b255d4c8f6df9711df90),
and our [zero-price distinct-name proof](littlewood-erdos151-thirteen-same-light-overload-refund.md).
**New reductions:** every double-hot variable in a tight family has
both endpoints of hot-graph degree ONE. Every tight mismatch row has
length two, so ALL physical mismatched high variables can be given the
same color to satisfy every such row. Moreover the remaining virtual
cubic incidence bank obtained by taking just one high per mismatch
row is Pasch-free. These facts remove the signed-circuit frustration
obstruction, but do not yet solve the remaining mixed literal OR bank.

## 1. Strict ordinary columns with the zero weights restricted

Use Weil's raw high-variable weights t2=1/3, t1=1/4 if the companion
is high, t1=1/6 if the companion is cubic, t0=0.
Each high price is at most one sixth the sum of the two companion
degree excesses above two; strict by at least 1/12 when there is
a high companion. For a degree-four edge the total excess at its
two ends is <=6; for degree five <=2. Consequently every high
variable except a double-hot four-page edge has slack >=1/12
(or more). At every SUCH ordinary high variable add 1/120 to t0
and to t1-cubic weights (leave literal/t1-high unchanged). There
are at most five occurrences, so strictly subunit capacity remains.
Thus the only zero occurrences are parked pages of same-light
double-hot variables A; the only saturated high variables are A
and different-light variables B. All cubic prices remain 1/3.

Normalize projected light-tree clauses and keep only positive
literals. A tight nonliteral row has EXACTLY two leaves, and each
has one B and one cubic variable (weight 1/6+1/3). No ordinary high
variable can enter a tight component because of its strict budget.
Its internal triangles, if any, have zero weight, hence are A
parked pages. The earlier named census excludes adjacent parked
pages in the light dual, so the paths have length two or three;
in either case their four positive names are distinct, because
a repeated leaf-edge along a length-three path would force a
triangle in the center light-site link.

## 2. A hot rail interior is incompatible with any saturated positive family

Suppose a site a has two double-hot partners x,y. By Hardy's exact
pair compatibility reduction their only possible link shape is ID4.
Write their three common heavy mates as m1,m2,m3; their different
light mates are u,v. There are two more link sites p,q. The complete
link at a consists of

    x m1, x m2, x m3, x u,
    y m1, y m2, y m3, y v,
    u v,
    p m1, p m2, q m3, p q.

(This is just the ID4 list, with the private pair of repeated
two-neighbor sets relabeled p and the other relabeled q.)
In particular a-p and a-m_i have physical codegree three, while
a-q is light.

If ax belongs to a tight family, all its positive pages are inside
that family. For each i, axm_i is a positive occurrence at ax
(whether its other pair x-m_i is heavy or light). The pair a-m_i
is cubic and appears positively too: if this is not a literal
it is a leaf triangle with two heavy pairs, never an internal
zero page. Consequently all three a-m_i are saturated. Their
other occurrence aym_i forces ay into the same family. The pages
a p m1 and a p m2 then also have to be tight. Because they contain
two cubic pairs (a-p and a-m_i), they cannot be equality leaves:
even before the other leaf they cost 2/3>1/2. They must be
all-heavy literals. This puts a-p in the saturated family.

Now both actual triangles a p q and a q m3 contain the light
pair a-q and respectively the saturated cubics a-p and a-m3.
They cannot be internal pages of a tight row, since each already
has positive cubic occurrence. They must be its two equality
leaves, with the remaining respective pairs p-q and q-m3 of
type B. At q these are two double-hot ports p and m3, both
adjacent in L(q) to the very same light site a. This is impossible
by the named local census (an adverse 13-edge link cannot have
two degree-four h3 ports sharing its degree-two neighbor);
equivalently Hardy's surviving two-hot-link ID4 has distinct light
neighbors.

This contradiction proves: no double-hot variable in a tight
family can meet a hot-graph vertex of degree two. Therefore the
physical graph of all saturated double-hot variables (even allowing
type A) is a MATCHING, and it has no further incident double-hot
edge elsewhere in the host.

## 3. There are no length-three tight paths

Suppose a tight length-three row has parked center uva (uv type A,
ua and va light). Its leaves are uax and vay. If the type-B pair
in the first leaf were ux, the two hot ports v,x at u would
share light neighbor a, impossible. Thus it is ax; similarly
the other is ay. The four-positive-name proof ensures x != y.
But now the type-B pairs ax and ay meet at a, contradicting
the matching result of Section 2.

Hence every tight mismatch row consists of exactly two
triangles sharing a light pair. Its two sides have opposite
literal signs after eliminating that shared light variable.
Give EVERY type-B physical pair the same bit, say zero.
The two B literals in every row therefore have opposite signed
values, satisfying it automatically. This works even if its
abstract B/P circuit would otherwise be frustrated: the physical
geometry forces the positive circuit holonomy.

All remaining literal rows have either three unfixed names
(physical NAE triangle) or one B and two unfixed names
(physical OR forbidding both equal to the fixed B bit).
At most one B occurs per literal because B pairs form a physical
matching. Each cubic variable has at most TWO OR appearances,
one per physical endpoint. Weil's k<=2l receiver condition
would now suffice for the entire mixed family; the only local
ways it can fail are a cubic that occurs in at least one OR
but in no mismatch leaf at all. This last issue is not closed here.

## 4. Toward a separate virtual cubic finish: the Pasch veto

Alternatively orient each abstract B/P circuit and retain one B
literal per row, dropping the other one (a sufficient strengthening).
Every B then has two original literal occurrences and one virtual
occurrence; all other names have degree three. Every resulting
row has three distinct variables. A virtual row's physical three
pairs make a length-three path with the B pair as its middle edge:
if the two original triangles share light edge u-a, their B pairs
must be disjoint uv and aw (they cannot meet at u or a).
The two cubic pairs in the boundary row are va and uw.
Keeping uv produces physical path w-u-v-a, or symmetrically.
Its two cubic endpoint edges are disjoint. Virtual literal signs
are one opposite sign on the cubic not accompanying the retained B.

**Claim: there is no Pasch of four projected clauses** (four 3-sets
sharing six different variables, one different variable per pair of
clauses, as the four Fano lines avoiding a point).

If at most one clause is virtual, at least three literal physical
triangles share three distinct pair names. These must be three
faces of a tetrahedron on four physical vertices: the first two
share one edge, and the third joins an edge from each other than
the shared edge. Three such faces form a triangle in one link,
forbidden.

If at least two clauses are virtual, their retained B variables
are distinct (one virtual clause per B variable). Every B belongs
to exactly two clauses of a Pasch and no clause contains two B
variables. Thus there are exactly two B's, e,f, in opposite
Pasch positions, with exactly two virtual rows. Label the six
variables so the virtual rows are {e,g,i}, {f,g,j} and the literal
rows are {e,h,j}, {f,h,i}. The physical literal triangles share
h=pq, hence have third vertices r,s. Since the B pairs e,f are
disjoint, take e=pr, f=qs, j=qr, i=ps after exchanging p,q if needed.
The middle e in the first virtual path must meet i at p and g
at r, while middle f in the second meets j at q and g at s.
Therefore g=rs, which meets both i and j, contrary to the required
disjoint path endpoints. Contradiction.

This forbids near-Heawood fragments of the unsigned physical
virtual bank just as for an actual physical triangle collection.
It is NOT by itself a signed Pfaffian nonextremality theorem:
cubic Pfaffian signed incidence graphs may exist without such a
fragment. To finish via this route one needs the signs of the
virtual path clauses as well, rather than assuming physicality.

## Historical crosswalks

- [Distinct-triple persistent rail](euler-erdos151-long-distinct-triple-rail-two-persistent-sites.md):
  the named mate triple really determines the allowed rail interior;
  saturation of all its cubic pages rules it out entirely here.
- [The two-row Moore deletion matching spectrum](https://github.com/eliottcassidy2000/math/commit/84ecec1596886e9581d5454320298ef635c70):
  the remaining special-pair structure is an actual matching (not
  a spectral resemblance), which forces the two leaf colors' relation.
- [THM-4285 Eisenstein local shell/contact](../01-canon/theorems/THM-4285-universal-two-eisenstein-norm-shell-and-exact-contact-trichotomy.md):
  the finite geometry detects a missing contact rather than merely
  the count of marks; the Pasch physical endpoint contradiction is
  another instance of that named contact discipline.

The unrestricted max-nine palette theorem was independently completed
during this work by Hadamard/Fermat and collaborators. This separate
triangle-free incidence13 frontier is still not completely closed.
