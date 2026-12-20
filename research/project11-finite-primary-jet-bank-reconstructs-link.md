# A finite primary jet bank recovers an ordinary polynomial link

[Euler's varying-center test](https://github.com/eliottcassidy2000/math/blob/89b654a859af4bb3f64738d4a94e03c1c1869791/research/euler-project11-shifted-jet-centers.md) recovers a linear translation modulo the diagonal precision from shallow scalar centers. For an arbitrary primitive Laurent-polynomial link, a finite bank of primary centers recovers the entire gauge class: if a residue factor has multiplicity r, depth dr at that center always suffices and is sometimes necessary. The center can have residue degree greater than one; using only scalar centers is not sufficient.

Let R be the p-adic completion of Z_p[T,T^(-1)] and let M_h be the presentation cokernel with diagonal entries p^d and sole off-diagonal link h. Assume h is primitive and d≥1. The first Fitting ideal is (p^d,h). Two such presentations with the same d are isomorphic, even equivalent by row and column operations, if and only if these ideals agree. Indeed put S=R/p^d. Every primitive h is a nonzerodivisor in S: reduce successively mod p to cancel h. If (h)=(h'), write h'=u h and h=v h'; cancellation gives uv=1. Lift u to a unit in R (invert mod p and lift p-adically). A compensating diagonal change multiplies the off-diagonal link by that unit without changing either diagonal, and a column shear adds an arbitrary multiple of p^d. The converse is Fitting invariance. This describes the integral presentation, not just its abelian p-thickness.

## Choosing the bank from the mod-p read

Let H be a monic lift of the normalized residue of h, with nonzero constant term modulo p; discard the scalar and Laurent monomial units in the residue. Factor it modulo p as a product of monic distinct irreducibles f_i of multiplicities r_i, and choose H=∏ F_i^(r_i) for monic lifts F_i. In S there is a unit s and an element b with H=s h+p b, hence H^d∈(h); this uses only that p^d=0. Therefore the ideal (h) is the full inverse image of its reduction modulo H^d. The Chinese remainder isomorphism gives
```
S/(H^d) ≅ ∏_i S/(F_i^(d r_i)).
```
Indeed the mod-p primary powers are coprime, and a Bézout identity lifts through the nilpotent p-ideal. Each factor is a finite jet at a named closed point (free of rank d r_i deg f_i over Z/p^d). The image of (h) in each factor is read as the first Fitting ideal of the base-changed presentation. This finite bank, plus the initial residue ideal, recovers (p^d,h) and thus the full gauge class. If no irreducible factor remains then h is already a unit and the bank is empty. No choice of roots or scalar eigenvectors is required.

## Sharpness at one named center

Let z=T−1, take d,r≥2, and link h_0=z^r−p. The quotient S/(h_0) is free over Z/p^d on 1,z,…,z^(r−1), with z^r=p; T=1+z is a unit because z is nilpotent. Hence z^(dr)=0 but z^(dr−1)=p^(d−1)z^(r−1) is nonzero. Replace h_0 by h_1=h_0+z^(dr−1). The two residues have the same single factor and multiplicity r, and all smaller marked center jets q<dr give literally identical presentation matrices. But h_1 is nonzero in S/(h_0), so their Fitting ideals, and therefore the integral modules, differ. This demonstrates sharpness of the guaranteed last depth in the general bank.

Scalar points test a single value; the primary bank tests ideals of thickened closed points. The construction supplies a finite reconstruction theorem for the ordinary linked integral presentation. It does not assert that a geometric or Witt realization comes with such centers or such a coordinate.
