# Registered Paley seams: exact rank at every coefficient prime

This is a finite test of simultaneously retaining tournament orientation and a specified Frobenius permutation of the middle ports. It combines the [tournament symmetry restriction](https://github.com/eliottcassidy2000/math/blob/22043a67e7c52f2c1dc052e81fd807454e7487c0/research/lagrange_tournament_automorphism_half_seam_paley_covariance_20261212.md) with the [registered-seam restriction](https://github.com/eliottcassidy2000/math/commit/f3cbd621ffd983e0e6f1de17b765901b67c0665d). The result distinguishes a genuine modular rank loss from repeated coefficients that merely describe fewer allowed registrations.

Let p≡3 mod 4 be prime, f odd, q=p^f, and take the Paley tournament on F_q. Use the semilinear affine group consisting of maps x↦a x^(p^j)+b with a a nonzero square. These are tournament automorphisms. Keep the label Frobenius σ:x↦x^p and allow only middle seam permutations in this group that commute with σ. Write the integral difference lattice for the span over Z of the matrices P_g−I (one per allowed map). We do not need to identify the full automorphism group of the Paley tournament.

## Extension fields: a primitive lattice with a one-row decoder

For odd f≥3, commuting with σ forces a,b∈F_p, by equality of the two affine expressions; conversely these choices commute. The requirement that a be a square in F_q is equivalent to being a square in F_p because f is odd. The allowed group is the direct product of the affine-square group on F_p with the Frobenius cyclic group of order f, and its order is h=f p(p−1)/2.

There is a free orbit. Let z be a normal basis generator of F_q/F_p. The f conjugates z,σ(z),…,σ^(f−1)(z) are a basis; their sum is a nonzero element of F_p (otherwise the basis has a nontrivial relation). Hence 1 has the same nonzero coefficient in every basis position. If a σ^j(z)+b=z with j nonzero, the left-hand identity z−a σ^j(z)=b uses only two basis positions and cannot equal a nonzero scalar; if b=0, the two basis vectors are independent. For j=0 the equation forces a=1 and b=0 since z∉F_p. Thus the stabilizer is trivial.

Read just the row of z, under the convention (P_g)_(z,g(z))=1. For g≠1 the corresponding difference vector restricts to e_(g(z))−e_z; these form an integral basis of the zero-sum lattice on the free orbit. Reading all columns of that row other than z selects an identity minor. Consequently the full difference lattice is primitive in the ambient integer matrices, has rank h−1, and has that rank after reduction modulo every prime. The same conclusion holds after X(P_g−I)Y if X,Y are unimodular; genuine binary tournament complement lines can supply them via the near-transitive cycle example in the earlier note.

For q=27 the registered group has order 9, and the affine dimension is 8, with no characteristic loss. In the explicit F_3[x]/(x³−x−1) model one can take z=x²; the direct replay produced two free orbits of size nine. The unrestricted affine-square group, by contrast, has 338 difference directions over the reals by the arc-transitive formula. Fixing Frobenius is not a small generic perturbation of the unregistered seam.

## The prime-field limit: a modular loss at exactly p

At f=1 Frobenius is the identity and the allowed group is just translations and multiplication by squares on F_p. Put d=(p−1)/2. Its affine dimension over characteristic zero is 2d² by arc transitivity. Over every field of characteristic different from p it is also 2d²: extend scalars to include p-th roots of unity, take Fourier projectors for the translation group, and use square multipliers between character coordinates. This generates every matrix unit within each of the two size-d nonzero character orbits, and only those plus the scalar coordinate at zero. The translation projector denominators use p but not d, so this argument still applies in characteristic dividing d.

In characteristic p the answer is instead

    rank_Fp span(P_g−I) = 3d(d+1)/2 − 1,
    loss from characteristic zero = (d−1)(d−2)/2.

To see it, write F_p-valued functions on F_p as polynomials of degree at most p−1. Translations span all derivative powers ∂^j for 0≤j<p, by Taylor expansion and Vandermonde inversion in the p translation parameters (all j! are invertible). Square dilations span the projectors E_i onto monomials with degree congruent to i modulo d, since their cyclic group has order d prime to p. All affine maps are products of the two types, so the algebra spanned by them is the span of ∂^j E_i. For fixed j these maps have disjoint input degree classes; distinct j have differing degree shifts. Each map is nonzero exactly if its class meets {j,…,p−1}, because the relevant falling factorial is nonzero. Hence the dimension is Σ_(j=0)^(p−1) min(d,p−j)=3d(d+1)/2. The difference span has codimension one in this algebra: it is precisely the kernel of its action on the constant function. The action on constants is the coefficient sum, even in characteristic p. The formula applies over any extension of F_p.

At p=7 the rank goes from 18 to 17; at p=11 it goes from 50 to 44. Exact elimination checked the two characteristic cases at p=3,7,11,19,23, using characteristic two for the non-p checks. The contrasts are integral, but the prime-field lattice need not be primitive. No rank-orbit argument based only on the real covariance would see the loss.

This is a port-level Frobenius calculation in a finite model. It neither identifies different places nor constructs a bundle or a modification; such data would be needed in a genuine absolute-shtuka comparison.
