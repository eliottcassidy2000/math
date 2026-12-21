# The first wild thick affine rung has an Artin–Schreier outer shear

[Completion through n=2p](https://github.com/eliottcassidy2000/math/blob/38be38271b24a28f38694f209e86424a7d5273ce/research/weil-thick-affine-complete-through-twice-characteristic.md) is sharp for completion at two. At **n=2p+1**, p≥5, the additive normalizer of the second-rung action (H=R^\times\rtimes\operatorname{Aut}_{ring}(R)), (R=\mathbb Z[y]/(p,y)^n), has **index p over H**. The extra maps are quadratic shears into the socle, carrying the square of an Artin–Schreier polynomial. So the first complete rung of the original tower is at least three; the further normalizer is not computed here.

## The only normalized ambiguity

Normalize g to fix 1 and y as in the previous note. In the 2-weight, the only degrees are 2,p+1,2p. Write
```
 f=g(y²)−y²=a y^(2p)+b y^(p+1)+c y².
```
Commutation with y↦y+p gives Δf=0. In degree p this says (p(p+1)b+p^p\binom{2p}{p}a=0\bmod p^{p+1}), so (b=-2a p^{p-1}\bmod p^p), using the binomial residue 2. In degree one it gives (2pc+(p+1)p^p b=0\bmod p^{2p}); the degree-2p contribution already vanishes there. Thus (c=a p^{2p-2}\bmod p^{2p-1}). Put
```
 F=(y^p−p^(p−1)y)^2.
```
Then f=aF, in the socle ((p,y)^{2p}). The socle is acted on through the linear tangent substitution (y↦d y+b_0p) over F_p. The expression (y^p-p^{p-1}y) transforms there by d and F by d²: the translation terms cancel. In particular every tangent-identity substitution fixes F. Also F is killed by the maximal ideal.

Even without knowing g(y³), conjugation by normalized g sends σ±: y↦y±y² to the honest substitutions y↦y±y²±aF. Apply the two conjugacy identities to y² and subtract. Products of F with y or y² vanish and both substitutions fix F, so (4g(y³)=4y³). For i≥3 once g fixes y^i, it commutes with y↦y±y^i, which again fix F. Signed subtraction on y² gives (g(y^{i+1})=y^{i+1}). Thus a normalized g fixes all monomials except y² and has exactly the displayed possibility.

## Every possibility really lifts

Let (g_a(v)=v+a[v]_2F), where ([v]_2) is the coefficient of y² mod p. This has inverse (g_{-a}) as ([F]_2=0). For a substitution y↦h, its conjugate is substitution y↦h+a[h]_2F). On y, equality is the definition. On y², the only difference on the left before canceling the inverse shear is (a[h^2]_2F=a d²F), with d the linear coefficient of h modulo p. On the right the substituted F is d²F; terms involving hF vanish. On y^j for j≥3 all quadratic coefficients vanish mod p and comparisons are immediate. This checks the entire additive basis.

For a unit v, the conjugate of its multiplication is multiplication by (g_a(v)) followed by the substitution
```
 y ↦ y + a [v]_1/[v]_0 · F.
```
Here the quotient is taken mod p. On 1 this is the required unit, on y it matches the additional (a[v]_1F), and on y² the two contributions (a[v]_0F) from the output and the inverse shear cancel. All higher basis powers are unchanged by this correction. Thus g_a normalizes both generating actions of H.

Only g₀ lies in H: the stabilizer of both 1 and y in H is trivial. The parameters add because [F]_2=0, so the quotient of the normalizer by H is C_p. The translation subgroup remains characteristic by [Parmenides's all-thickness proof](https://github.com/eliottcassidy2000/abstract-structures/blob/972d043ecc2a64a8cdf73255c9a1328a903da49c/abstract-concepts/thick-affine-rails-complete-at-two-through-first-scaling-collision.md). The central scalar −1 still removes cocycles, so this is an actual ordinary Aut jump of index p, not a marked auxiliary calculation.

The [Exact center-port](https://github.com/eliottcassidy2000/math/blob/bc387750b31c8f902f5577e61d829cadb700ac10/research/automorphism-tower-halting-compiler-exact-center-port-and-two-state-gate.md) comparison here is specifically with retaining a named shear rather than counting center size. The [Pascal signed cancellation](https://github.com/eliottcassidy2000/math/blob/38be38271b24a28f38694f209e86424a7d5273ce/research/weil-thick-affine-complete-through-twice-characteristic.md) still propagates, but now only above the quadratic defect. The [nilpotent thick-point relator count](https://github.com/eliottcassidy2000/math/blob/8dba5467f92ea59479261d55c4b39085b33b25e9/research/euclid-lamplighter-radical-rail-two-relator-dichotomy.md) gives another size parameter, not the explanation of this exact jump.
