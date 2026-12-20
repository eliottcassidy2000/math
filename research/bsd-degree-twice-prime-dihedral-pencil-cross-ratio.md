# A rational cross-ratio bounds the dihedral pencil pattern beyond six conjugates

[Gauss's sextic analysis](https://github.com/eliottcassidy2000/math/blob/b184145103ebff28f85b499b24b878f9b112ac9c/research/gauss-bsd-sextic-pencil-sharp-mass-six-cycle.md) turns two different degree-two fibres into an alternating six-cycle of conjugates. For a short Weierstrass point P=(x,y) over Q of coordinate-field degree 2ell with ell≥5 prime, the same mechanism gives a dihedral action, but now there can still be **at most three bad rational pencil directions**. Consequently **any four distinct directions contain a primitive pencil**, independent of ell. This is a ceiling, not an assertion that three are achieved for every ell.

A nonprimitive pencil z=ax+by has [K:Q(z)]≤3 by intersection with the cubic, and the value is not rational since 2ell>3. As 3 does not divide the degree, its relative degree is two and it supplies a canonical involution fixing z. Distinct bad directions give distinct involutions. If there are at least two, say s,t, their product r has order m>1, and the subgroup they generate is dihedral of order 2m. Since every automorphism group of a separable field has size dividing its degree (use the fixed field), m=ell. Thus K is Galois with group D_(2ell); every bad involution is now a reflection r^e s. The equivalent conjugate picture has a two-colored alternating cycle of length 2ell.

## Fourier reduction to roots of unity

On W=Qbar⊗_Q K let the Galois group act on the K factor, linearly over Qbar. The r-fixed subspace cannot contain both coordinates because they generate K; choose a nontrivial r-eigenvalue ζ^j for which the projected ordered pair is nonzero, with ζ primitive of order ell. Choose a linear functional on its eigenspace retaining at least one of the two coordinates. Apply this functional to the ζ^j components of (x,y) and s(x,y), giving row vectors U,V respectively, with U nonzero.

For a bad direction represented by d=(a,b) the fixing equation is
```
d·U = ζ^(je) d·V .
```
If U,V are dependent, at most one direction annihilates both and there can be at most one other direction with a fixed given ratio, since distinct reflections have distinct exponents. Otherwise the map d ↦ (d·U)/(d·V) is a projective linear bijection. Thus four distinct rational bad directions would give four distinct primitive-cycle roots of unity with a **rational** cross-ratio. The tensor extension is used so the automorphisms do not also act on the scalar Fourier root.

## Why four such roots cannot have rational cross-ratio

Let the roots be z^a,z^b,z^c,z^d with z primitive of odd prime order ell and distinct exponents mod ell. If their cross-ratio is rational, then for some rational λ different from 0 and 1,
```
(z^a−z^c)(z^b−z^d) − λ(z^a−z^d)(z^b−z^c) = 0.
```
Expand and reduce exponents modulo ell. The resulting polynomial has degree <ell and the sum of its coefficients is zero, by substituting 1. Since the minimal polynomial of z is 1+T+…+T^(ell−1), it must vanish identically as a polynomial. But its six pair-sum terms initially have nonzero coefficients from ±1, ±λ, ±(1−λ). A collision of exponents must involve disjoint pairs. Of the three complementary-pair equalities at most one can occur: two would force equality of two base exponents after subtracting and dividing by 2. At least four coefficients therefore remain nonzero, impossible.

The result also proves the same three-direction bound for planar algebraic points that generate a degree-2ell coordinate field wherever every nonprimitive pencil has relative degree two. The cubic hypothesis ensures exactly that property here. For s queried pencils the named full-sector harmonic average is consequently at most (1+min(s,3)/s)/(2ell), since bad pencils give twice the mass of primitive ones. If K is not dihedral Galois, replace 3 by 1. This uses the same *full sector* comparison as the sextic analysis; it does not establish the kernel-to-sector comparison in the BSD manuscript.

## Cross-session uses

* [Sextic conjugate matchings](https://github.com/eliottcassidy2000/math/blob/b184145103ebff28f85b499b24b878f9b112ac9c/research/gauss-bsd-sextic-pencil-sharp-mass-six-cycle.md): the alternating cycle generalizes directly to prime half-length, but its available reflections alone would allow ell directions. The extra obstruction is projective.
* [Abelian cubic boxes](https://github.com/eliottcassidy2000/math/blob/76a4b678b74bf1b8c829247998279afcb1b1cabc/research/bsd-primitive-pencil-commuting-cubic-box.md): dihedral reflections do not commute. The equivariant Fourier pair replaces the affine signed cube for this action.
* [Paley prime traces and cyclotomic aliases](https://github.com/eliottcassidy2000/math/blob/a4a2e0bdc7add144c550af97ed05eb4d50bd2984/research/riemann-paley-half-prime-traces-isogeny-and-cm-rank-alias.md): keeping a marked cyclotomic phase can separate joint information that marginal counts erase.
* [Named double-coset law](https://github.com/eliottcassidy2000/math/blob/7efcf390dce1c05fd2a20c87e8178b2878dba898/research/gauss-bsd-rationality-named-sector-double-coset.md): converting the number of bad directions to sector mass keeps the point fixed across all pencils.
