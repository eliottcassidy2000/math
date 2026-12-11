# Uncapped equivariant evaluation has exact transport at every interior point

The [equivariant cusp calculation](riemann_cusp_mass_deck_equivariant_sectors_transport_20261211.md) gave limiting transport factor 1/d in each unitary sector. The factor is actually **exact pointwise** once all degrees are allowed. The proof uses a sum of powered orbit projections, not a pointwise scalar component or a local cusp approximation. It explains how the different inertia residues can be invisible to the unrestricted envelope.

Let pi:Y->X be a degree-d connected Galois cover of stable marked complex curves, étale away from the marked points, with the entire inverse image of the marked divisor retained. Use an arbitrary positive mass weight downstairs that is locally bounded above and below on the open curve and grows at most polynomially in the logarithmic distance at the cusps. Upstairs pull it back. For a nonzero finite-dimensional unitary representation rho, let E_Y^rho be the uncapped evaluation envelope of finite-mass rho-equivariant vector m-differentials, with norm density ||f||^(2/m). Let E_X be the scalar downstairs envelope. At every unmarked point u,

    E_Y^rho(u) = [E_X(pi(u)) · |pi'(u)|²] / d.

The assertion is not about optimizing over all scalar sections upstairs, does not claim equality with a finite degree cap, and makes no adelic or crystalline transport claim.

## Upper bound by powered scalarization

Fix a rho-equivariant vector differential omega of degree m and evaluation point u. If it vanishes there its evaluation is zero. Otherwise, in a local scalar frame choose a unit vector v in the direction of its value F. With the convention that the inner product is linear in its first argument, form the homogeneous invariant polynomial

    P_N(Z)=sum_(g in G) <rho(g)Z,v>^N,

and apply it to the vector differential to get a scalar differential `P_N(omega)` of degree mN. Invariance follows by permuting g in the sum, so this scalar differential descends to X without nonmarked poles. Unitarity gives

    |P_N(Z)| <= d ||Z||^N.

At Z=F, the identity term reaches the norm. Every other term that reaches it in modulus has rho(g)F equal to a root of unity times F, since g has finite order. Along degrees N divisible by the exponent of G, all these maximal terms have the same positive phase. The remaining finitely many terms are exponentially smaller after division by ||F||^N. Consequently |P_N(F)|^(2/(mN)) tends to ||F||^(2/m). The mass of the scalar upstairs differential is at most d^(2/(mN)) times the original mass. Its mass downstairs is exactly that mass divided by d. Taking N to infinity, the equivariant evaluation-to-mass ratio is bounded by 1/d times the pulled-back scalar envelope. An ordinary linear projection alone would not necessarily descend.

## Lower bound by a fixed equivariant seed

Choose a finite-mass equivariant vector differential eta of some fixed degree n that is nonzero at u. Such a seed exists by Riemann–Roch: impose a strict fractional pole margin at all marked points, prescribe a nonzero vector at u and zero values at all other orbit points, and project by averaging rho(g)^(-1) g^*. The action on the orbit is free because u is unmarked and the cover is étale there, so the seed's value at u survives projection. Positivity of the log canonical degree supplies all these conditions for a sufficiently large n.

Now choose any downstairs scalar differential sigma of degree m and finite mass. Multiply eta by (pi^* sigma)^N. Its evaluation density and mass density are weighted geometric means of the two original densities, with exponents mN/(mN+n) and n/(mN+n). The point value tends to the pullback point value of sigma. Away from zeros of eta, the mass density tends to the pulled-back mass density of sigma, and it is bounded by the sum of the two integrable densities via weighted AM–GM. Dominated convergence gives precisely d times the downstairs mass. Zeros of the nonzero seed have area measure zero. Taking the downstairs supremum gives the lower inequality and the identity.

## A supercritical noncommutation at the same double cover

The [supercritical pair-of-pants cusp law](https://github.com/eliottcassidy2000/math/commit/83ab2fe6c49678bafc2d185f30666d1a2e267bbc) has a genuinely global coefficient R_X>0 in E_X(z)~R_X/|z|² when the cusp weight is integrable at full pole. On z=u² with the sign character, every fixed-degree admissible section has strictly positive logarithmic deficiency at the ramified cusp. Even the normalized density |u|² E_{sign,M}(u) goes to zero for each fixed cap M, by the finite-dimensional bound and this positive deficiency. But uncapped optimization gives

    lim_(u->0) |u|² E_Y^sign(u) = 2 R_X.

Thus optimizing full leading pole coefficients inside that sector would give zero, while optimizing evaluations first gives a nonzero limit. This is a concrete noncommutation of degree optimization and the cusp limit, compatible with the exact transport identity and not evidence for a global absolute shtuka.

Replay: 528 finite cyclic unitary orbit checks verify the norm inequality for the powered scalarization and the limiting alignment of maximal terms. The proof does not require the group to be cyclic.
