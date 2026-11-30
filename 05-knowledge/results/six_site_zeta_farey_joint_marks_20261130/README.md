# The first six-site zeta loss, and an exact two-marker Farey coordinate

**Status:** all-size marked ratio/mediant theorem; structural recovery
through order seven; finite exact six-site checks. The 13/17 spectral
collision and the first obstruction at six are inherited.

## 1. Two triangles versus one hexagon: one signed cancellation

Write c_j for the number of directed simple j-cycles up to rotation,
and p_33 for disjoint unordered pairs of directed triangles.
For any six-site tournament the cycle-cover determinant expansion gives

    [u^6] det(I-uA)=p_33-c_6,

while [u^3],[u^4],[u^5] are -c_3,-c_4,-c_5. The
[odd-cycle packing formula](https://arxiv.org/abs/2307.05569) instead gives

    H=1+2(c_3+c_5)+4p_33.

No two cycles fit below order six. This identifies precisely what the
inherited [THM-499 collision](../../../01-canon/theorems/THM-499-the-spectral-reframe-boundary-H-is-finer-than-the-spectrum.md)
was hiding. The two records (p_33,c_6)=(0,0) and (1,1)
are the same under the signed difference but not the packing readout.

Here are explicit labelled representatives (lexicographic unordered
pairs, set bit reverses the forward arc):

| mask | H | (c_3,c_4,c_5,c_6) | p_33 |
|---:|---:|---|---:|
| 73 | 13 | (4,3,2,0) | 0 |
| 8233 | 17 | (4,3,2,1) | 1 |

Both have D(u)=1-4u^3-3u^4-2u^5. Their
[Mizuno–Sato](../ihara_mizuno_sato_marked_heights_20261130/README.md)
zeta functions, hence primitive closed-walk counts at every length,
coincide. The masks differ on just the three arcs {1,2},{1,3},{3,5}.

Mark vertices 0 and 2. Both singly marked denominators agree at
these sites: equivalently, at 0 the two deletion polynomials are
1-u^3 and at 2 they are 1-2u^3-u^4. But deleting both gives
1 for mask 73 and 1-u^3 for 8233. Namely, put y,z at those two
diagonal positions of X in det(I-XA), and u at the others.
The difference B-A is exactly

    -u(y-u)(z-u).

This follows by multiaffinity: the two polynomials agree when
either marker returns to the uniform weight u, and the joint
deletion sets y=z=0, fixing the remaining coefficient.
The entire single-vertex deletion deck is more information than
these two individual marks. It distinguishes this pair, and finite
enumeration at order six finds **32** profiles from full plus
unlabelled single-deletion zeta and no further H ambiguity.
No assertion that two marks are globally minimal is made.

## 2. A literal Farey statistic of the two ports

Let a_v count triangles using v and a_uv count triangles using both
u and v. Read c_3 from the zeta denominator's coefficient of u^3:
a_v=c_3(T)-c_3(T-v), and a_uv is the corresponding two-deletion
inclusion-exclusion. Define the ratio with an actual interpretation

    rho(u|v)=a_uv/a_v,

the fraction of the triangles at v also using u (when a_v>0).
For the displayed targets a_2=2, while a_02 is 1 and 2
respectively. The two-marker zeta therefore distinguishes the
literal Farey neighbours **1/2 and 1/1**. The individual
counts at both chosen ports stay the same.

**Exact construction and minimum order.** For a reduced p/q with
0<p<=q, every value occurs and the smallest order is

    2+min_(r>=p) [r+ceil((q-p)/r)].

To prove it, orient u->v (taking converse if needed). Write r
for the number of outgoing neighbours of v, and s for its
incoming neighbours other than u. A directed triangle at v is
exactly one arrow from the outgoing to the incoming shore.
There can be at most r such arrows into u and at most rs into
the other s sites. To give the reduced ratio p/q their counts
must be kp and k(q-p). Thus r>=p and rs>=q-p. Conversely for any
such r,s set precisely p arrows toward u and q-p arrows toward
other incoming neighbours across this rectangle. Direct each
other cross-pair backwards and all unused pairs arbitrarily.
The actual readout is p/q, with no common factor, proving the
bound. The endpoint 0/1 is attained on four sites by giving v
a triangle avoiding the other mark, and forbidding triangles
using both marks.

**Physical mediant.** Glue two marked tournaments along the same
oriented pair u->v. The unmarked parts remain disjoint. Across
them, direct every pair between opposite v-shores toward the
outgoing shore (so no new out-to-in arrow occurs); other cross
arcs can be chosen in any direction. Exactly the old triangles
through v survive, giving

    (a_uv,a_v)_glued=(a_uv,a_v)_1+(a_uv,a_v)_2.

This realizes the Farey mediant, not merely a label assignment.
Starting with primitive counts for 0/1 and 1/1, the standard
[Stern–Brocot recursion](https://www2.math.ethz.ch/EMIS/journals/SLC/opapers/s18jones.pdf)
keeps adjacent raw pairs unimodular and hence primitive.
It produces the whole rational interval. It does not claim that
the unmarked height of the glued tournament follows a mediant.

**What two scalar marks still do not see.** In a two-port Schur
complement of I-XA, the marked determinant is the bulk factor
times det(I-diag(y,z)K), where K is the two-port walk matrix.
It reads K_11,K_22 and K_12 K_21, not an oriented distinction
between K_12 and K_21: taking converse preserves all principal
minor data. Independent oriented return probes would be needed
for those two entries individually. This is distinct from the
[earlier determinant-seven two-cover transfer](../chanpak_tournament_sl2_20261124/FAREY-SEVEN.md),
which carries the two ordered outputs physically; the triangle
ratio above uses only joint occurrence, so it is legitimately
an observer of the two diagonal marks.

## 3. All two-mark deletions recover H through order seven

For any order, let a_i,a_ij be triangle incidences at sites and
pairs. Distinct triangles share at most two vertices, so the
disjoint pair count is the inclusion-exclusion sum

    p_33=binom(c_3,2)-sum_i binom(a_i,2)+sum_(i<j) binom(a_ij,2).

Every term is readable from the whole tournament and zetas after
deleting one or two vertices. At order six this already recovers H.

At order seven there is one more cancellation
[u^7]D=p_34-c_7, where p_34 counts a disjoint triangle and 4-cycle.
Let b_i,b_ij be the analogous 4-cycle incidences (read from
coefficient u^4 of the same deletions). Then

    p_34=c_3 c_4-sum_i a_i b_i+sum_(i<j) a_ij b_ij-2c_4.

The final equality is by inclusion-exclusion for possible
three-site intersection: the support of a directed 4-cycle is
a strong four-tournament and has exactly two directed triangles
(its outdegrees are 1,1,2,2, so count the transitive triples by
their sources). Therefore c_7 is recovered from its signed
coefficient and H=1+2(c_3+c_5+c_7)+4p_33. This theorem uses
the family of all two-mark placements, not one distinguished
pair on arbitrary tournaments. Higher odd-pair intersections
have not been reduced here.

## 4. Earlier ways that six hides more than one structure

* The [six-site bicycle](../../../01-canon/theorems/THM-2597-six-vertex-bicycle-modular-abelianization-cycle.md)
  already separates the cyclic C_6 rotation from the S_3 action
  on six perfect matchings. Its visible hexagonal support has
  only two matchings; completing the missing K_3,3 edges reveals
  all six. In the present problem it is not the order of a
  symmetry group that changes: the hexagon and a two-triangle
  cover use the same total degree. The shared lesson is to
  retain which supports can be used together before making the
  cyclic or determinant quotient.
* The [pointed quartic resolvent lift](../../../01-canon/theorems/THM-3157-pointed-resolvent-c3-lift-edge-hexagon-and-relative-tournament.md)
  starts with six tetrahedral edges folded to three opposite
  pairs; it takes an owner and an oriented three-cycle to lift
  them to an oriented edge hexagon. Here the two singleton
  returns already agree and the first visible term is the
  **joint** marker. In both cases the missing datum is
  relative, not an additional tally of individual sites.
* In the [level-11 eta packet](../eta11_signed_metagraph_bundle_20261130/README.md)
  three positive and three negative symbols disappear in the
  unmarked signed sum. This shares the exact diagonal kernel
  (a,b)->a-b: a simultaneous increment of both species is
  invisible. In the six-site determinant those species
  are p_33 and c_6, and the Hamilton observer weights only
  the first of them. No modular-form equivalence is asserted.

Run node replay.js for the six-site masks, full one-deletion
census, 36 seeded seven-site controls, and the marked-fraction
construction on 435 small pairs.
