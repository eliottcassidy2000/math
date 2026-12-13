# Square grid multi-shields: the sharp arm cost and an exterior switch with shared support

[Shannon's weighted independent-star construction](https://github.com/eliottcassidy2000/math/commit/ab4ea964ce370540d491b8a46fed01a3b8f5e7c7)
prices one coverage, then repeats it to obtain many witnesses.
[Gauss's shared helpers](https://github.com/eliottcassidy2000/math/commit/6f19ca63d8d8292fbc06c9a1790237bc708b809a)
save exterior vertices without reducing the incidence cost.
For fixed multiplicity κ≥2, a square L×L grid admits a
non-repetition construction with *sharp leading arm membership*
(κ+1)L² on each shore. The shared-helper version still has
a large exterior augmentation.

## Sharp one-shore membership cost for κ-fold coverage

Count incidences with A vertices and grid tips in stars that
contain A vertices. To shield each missing A–tip pair κ times,
each tip must lie in at least κ such stars. If any tip in
a row uses exactly κ, all of its κ stars must contain every
A vertex of a different row. Those stars then contain tips
only from that one row. The chosen κ stars for different
rows with such a tip cannot coincide.

If R rows contain a tip using exactly κ stars, the shore
incidences number at least κ R(L−1). The tip incidences
number at least L[(κ+1)L−R]. The sum is at least

    (κ+1)L² + R [κ(L−1)−L] ≥ (κ+1)L²

for L≥3. The κ=1 variant instead has exact minimum
2L²−L, attained by individual-row complements.

For the upper bound take a finite field F_q with
q≥κ+1 and q²≥L, and q=O_κ(sqrt(L)) (a power of two
suffices). Give each row its own affine polynomial over F_q.
Use the κ+1 evaluation positions as digit positions.
A row code V_i consists of the κ+1 pairs (position,value).
Distinct codes have at most one common position-value pair,
so |V_i\V_j|≥κ. For each coordinate make a star containing
the tips of rows with that coordinate and the A vertices
of rows without it. It is independent and supplies at least
κ distinct witnesses for each missing arm. Each tip enters
exactly κ+1 such stars and the total A membership is
O_κ(L^(3/2)). Thus (κ+1)L²+O_κ(L^(3/2)) matches the lower
bound in leading order. This saves a full factor at large κ
compared with repeating a one-coverage square shield κ times.

Carry out the same construction for B. Two A vertices already
share at least (κ+1)(q−2) stars, enough to cover their
missing edge; similarly on B. Add κ separate all-tip stars
to cover tip-tip pairs if desired. In the private-incidence
version the whole construction then costs
(3κ+2)L²+O_κ(L^(3/2)) exterior vertices. Only the one-shore arm
constant is asserted sharp; the joint optimum with tip-tip
coverage is not proved.

## Sharing the supports does not hide the repair

Within one evaluation position the tip sets of the q value
stars are disjoint. Each has at most qL tips (there are at
most q affine polynomials for a given value at a position).
As in Gauss's construction, number those tips in each star.
A helper at slot j supports the j-th tip incidence in each
applicable star. Those incidences form an induced matching:
a tip belongs to exactly one of these stars, and the
witness stars are independent. Give helpers for this layer
no other connections than the matched tips and matched
stars; use separate private helpers for the A-side arms.
Now the number of shared tip-support helpers used across
the κ+1 evaluation positions is O_κ(L^(3/2)), despite the
Θ_κ(L²) tip incidences.

Nevertheless the [private-support switch](https://github.com/eliottcassidy2000/each-problem/commit/475b482d76824e404ca1d90ef18a1bdbd467f356)
has a shared-support analog. In each nonsingleton value
star, cyclically permute its assigned helpers and add the
new tip–helper incidences. Each proposed edge shares just
its one star as an old witness: the helper only sees
stars in this layer, and its destination tip belongs to
only one. Each matched old star–helper arm and star–tip
arm gains precisely one page. No triangle uses two new
edges since the new edges join tips to helpers and both
those families are independent. Distinct layers use
different helpers, so all moves coexist without deletion.

In a square every nonempty evaluation star carrying tips
has at least L of them. The two shores therefore permit
adding exactly 2(κ+1)L² new tip–helper edges in this shared
version, without touching the marked grid. This is why it
remains an obstruction to a shape-only *internal* repair,
not a bounded-gap extremizer for Erdős #600.
