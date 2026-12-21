# What the primitive eigenvalue field forgets, including an exact conductor drop

Use [single primitive-read shear rigidity](https://github.com/eliottcassidy2000/math/blob/81180ac4a7c2214e3b690482e119a6e58d1b8a98/research/shannon-riesel-unit-shear-spectral-rigidity-all-orders.md) at odd order n≥7. Write ζ=ζ_n and λ=ζ+ζ^−1+ζ^q+ζ^−q for q a unit not ±1. For the marked eigenvalue, equality under a Galois conjugation is equality of the four exponents. Thus the stabilizer is
```
H = {±1},             if q² ≠ ±1 mod n;
H = {±1, ±q},         if q² = ±1 mod n.
```
Indeed the image of exponent 1 must be one of these four, and q itself preserves the set exactly when q²=±1 (the other possibilities q²=±q would force q=±1). Therefore the eigenvalue field K=Q(λ) is the cyclotomic fixed field of H, and its degree is φ(n)/2 or φ(n)/4 respectively. The eigenvalue's algebraic conjugates all arise at unit frequencies, and each occurs with multiplicity |H| in the full spectrum since the primitive-read equality also rules out an imprimitive match.

So although the actual eigenvalue identifies the shear, every generic shear at the same n generates *the same* maximal real cyclotomic field. In contrast, the exceptional subfields at the same n distinguish their shear classes, since H recovers {±q} and inverse is already a sign. Example: at n=105, there are ten generic classes with the same degree-24 field, and three exceptional classes with distinct index-two subfields of degree 12. Count by CRT: eight roots of 1, none of −1, and φ(105)=48; after excluding ±1 the six exceptional parameters pair by sign, while forty generic parameters have four-element sign/inversion orbits.

## A conductor drop visible in the torus clock

Among divisors of n, the field's least cyclotomic modulus is **n**, except when n=3m, 3∤m, and q is the isolated sign flip (q≡−1 mod 3, q≡1 mod m, or its negative). In that case it is m, and K is Q(ζ_m+ζ_m^−1).

In fact containment in Q(ζ_(n/p)) requires the whole reduction kernel of (Z/n)^×→(Z/(n/p))^× to lie in H. If p²|n this kernel has odd order p and cannot lie in H. Otherwise it has order p−1, leaving only p=3 or p=5. For p=5 it would have to equal the order-four H, impossible because −1 modulo n is not trivial on the other odd prime-power coordinates (n≥7 excludes the pure single prime 5). For p=3 it is the isolated sign flip just described, which lies in H exactly in that exceptional class. After dropping 3 the field is the entire maximal real subfield at m; it cannot descend to a proper divisor of m since a reduction kernel of order >1 would have to lie in {±1}, and at these odd m≥5 the only prime that could permit this is 3, not present. This proves the minimal divisor statement. It is also the cyclotomic conductor among all moduli, using the usual cyclotomic intersection identity Q(ζ_u)∩Q(ζ_v)=Q(ζ_gcd(u,v)) when one modulus is odd.

The drop has an explicit signal formula. With CRT write a primitive n-th root as η·ω with η primitive of order m and ω primitive of order 3. The exceptional shear replaces ω with ω⁻¹ while keeping η fixed, hence λ=(η+η^−1)(ω+ω^−1)=−η−η^−1. Thus one full spectral mark still identifies the shear when n is named, even though the field has forgotten the 3-rung. This is a finite torus graph result, not a Riesel covering.
