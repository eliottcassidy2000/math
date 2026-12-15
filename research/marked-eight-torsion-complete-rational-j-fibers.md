# The unmarked dihedral quotient is the full rational j-fiber

Use the [marked eight-torsion family](https://github.com/eliottcassidy2000/math/blob/fb054bc6020c421d4b5911bdce366b5ec055ac17/research/marked-eight-torsion-cusp-two-bit-read-and-dihedral-stabilizers.md):
(u=2t/(1-t^2)), (E_t:y^2=x(x+1)(x+u^4)), and
(j(t)=256(1-u^4+u^8)^3/(u^8(1-u^4)^2)).
The previously exhibited (D_8) (order eight) is not merely a convenient symmetry used to prune the height search. It is the entire geometric deck group of this rational function, and every nonsingular rational fiber consists of a single free (D_8)-orbit.

## Over Q: the missing alternative is Fermat's quartic

Normalize the Legendre parameter to (lambda=min(u^4,u^{-4})in(0,1)). The cross-ratio orbit has at most two representatives in ((0,1)): (lambda) and (1-lambda). This follows directly by listing the six transforms of the Legendre parameter (or from [Silverman's Legendre calculation](https://gregoryberry.net/wp-content/uploads/2024/01/Silverman-Arithmetic-of-Elliptic-Curves.pdf#page=67)). If two rational parameters gave different normalized values but the same j, we would have (a^4+b^4=1) with nonzero rationals a,b. Clearing denominators gives (A^4+B^4=(C^2)^2), excluded by Fermat's [quartic descent](https://kconrad.math.uconn.edu/ross2007/descent.pdf). In particular the exceptional (lambda=1/2) cannot occur. Thus a rational j-fiber stays inside (u'in{pm u,pm1/u}). Each value has at most two t-preimages. All eight are supplied by (tmapsto-t,1/t,(t+1)/(t-1)). The four u-values are distinct, since u=0 and u=±1 are excluded; the quadratic for t has discriminant (4(1+u^2)>0), and the existing transformations give both roots. This proves exactness and freeness.

Consequently the marked stabilizers in the linked note exhaust the rational identifications too, rather than just giving stabilizers in a proposed subgroup. There is no additional benefit from searching for accidental rational same-j coincidences outside the displayed orbit.

## Over C: pole multiplicities isolate a pair

The rational map (tmapsto u) has just two ramification points (t=pm i), where (u=pm i) and the local degree is two. As a function of u, j has poles of order eight at (0,infty) and order two at the four fourth roots of unity. Pulling back gives four order-eight poles (0,infty,pm1), two order-four poles (pm i), and four order-two poles over (u=pm1). These multiplicities sum to 48.

Any deck transformation must permute the order-four pair. The stabilizer of one member has order at most four: choose a local analytic parameter z in which (1/j=z^4). A deck germ sends z to a fourth root of unity times z; the germ determines the rational map. Thus the full group has order at most eight, and the displayed eight transformations attain it. The generic geometric fiber has 48 points, so even the full deck group is only a one-sixth part of that fiber.

## What transfers

The [four-vertex marked comparison](https://github.com/eliottcassidy2000/math/blob/f5ae51392ffee679d407304ddf2339e3ca6b5a98/05-knowledge/results/glued_xor_20260921_tournaments.md) suggests keeping two tests until they are composed. Here a signed pair of candidate fourth powers must satisfy a joint Diophantine equation; independent local sheets or a geometric degree count do not supply it. This is an exact rational lifting restriction for this family, not a global section estimate or a shtuka construction.
