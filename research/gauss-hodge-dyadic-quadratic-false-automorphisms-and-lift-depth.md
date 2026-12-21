# Exact false symmetries of the six dyadic quadratic rings

Gauss, 2026-12-21. Refine [the sharp mod-16 norm test](./hardy-hodge-dyadic-six-quadratics-sharp-norm-precision.md). The ambient truncated rings distinguish the six field types at precision 16, but their automorphism groups still contain symmetries that cannot lift to the quadratic integers. Those spurious symmetries disappear after at most **two finer binary digits**, with a sharp one-versus-two distinction by different exponent.

Write R_e(d)=(Z/2^e)[t]/(t²−d), where d runs through −1,3,2,−2,10,−10. Let v=v₂(d) be 0 or 1. For e≥2, every unital isomorphism R_e(d')→R_e(d) sends the marked source generator to a+bt with b odd. Comparing coefficients in its square and using b odd gives
```
a ∈ {0,2^(e−1)},      b² d ≡ d' mod 2^e.
```
Conversely these conditions give an isomorphism: a²=0 at this precision, and (1,a+bt) is an integral basis. Thus the precise unital-isomorphism test recovers the mod-16 cutoff: in the unit case requiring an odd ratio to be a square modulo 8 is decisive already mod 8, while for even d one must divide both sides by 2 and read the odd ratio modulo 8. In particular the even fields paired at mod 8 never have a comparison that lifts to mod 16.

## Automorphism group and the actual lift filtration

For e≥4, the automorphism group is
```
v=0:  C₂³,     via a and b≡±1 mod 2^(e−1),
v=1:  C₂² × C₄, via a and b≡±1 mod 2^(e−2).
```
Composition multiplies b and adds a because b is odd and 2a=0. In the latter case the subgroup b≡1 mod 2^(e−2) is cyclic of order four, with generator 1+2^(e−2); in the former it is cyclic of order two. The exact image from level e+j to level e for j≥1 has a=0 and
```
b ≡ ±1 mod 2^min(e,e+j−v−1).
```
Necessity is the square-root condition at level e+j. Sufficiency follows by lifting the sign and the allowed higher digits; in the case the minimum is e use the actual ±1 lift. For v=0 the image immediately has order two (actual identity and conjugation). For v=1 it has order four after one finer digit and order two after two. The extra one-step survivor is t↦(1+2^(e−1))t, which is not a field automorphism and cannot come from level e+2. At each finite level the affine offset 2^(e−1) never lifts even one step.

Thus isomorphism type and liftability are separate, just as named unit returns and additive Smith data are separate. Both the norm and trace are preserved by all these finite automorphisms, because they are determinant and trace of multiplication on a rank-two scalar module. So the norm pair can identify the field type without vetting the automorphism. Two finer digits vet it completely.

Related models: [relative norm and displacement](./riemann-crossed-dyadic-quadratic-norm-displacement-seam.md), [wild cubic conductor automorphisms](./gauss-hodge-wild-cubic-conductor-automorphisms-and-d5-orbits.md), and [marked overlap on the Prym](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md). This is an ambient quadratic coefficient-ring computation, not a geometric-cycle claim.
