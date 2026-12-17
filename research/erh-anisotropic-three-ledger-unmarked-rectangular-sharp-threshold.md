# The unmarked three-coordinate rectangular regime starts at C=A+B

The [marked rectangular classification](https://github.com/eliottcassidy2000/math/blob/c1d8fc57e1f350a492b7e00be5e9f82f390b72ae/research/erh-anisotropic-three-ledger-rectangular-regime-exact-packing.md) and the [unmarked very-tall theorem](https://github.com/eliottcassidy2000/math/blob/8aa9c1a385cf1113dc2c433d133a8cbe5c888ded/research/ramanujan-anisotropic-ledger-unmarked-tall-regime.md) actually meet at the rectangular boundary for **three** coordinates. For A,B≥1 and **C≥A+B**, the unrestricted minimum largest integer weight is (2A+1)(2B+1), and **every** optimizer assigns that weight to C. Thus the earlier classification by subgroup/quotient tilings covers every optimum in this regime, without a marking assumption.

## Projection and strict exclusion of the wrong assignment

It suffices to prove the claim at C=A+B by restricting any taller box to that subbox. Put D=2A+1, E=2B+1, F=2C+1=D+E−1 and P=DE. Positional packing shows that the optimum is at most P. If the largest weight W belongs to C, the marked theorem gives W≥P. Suppose instead W≤P belongs to a short coordinate, say A, and write b,t for the weights on B and C divided by W. Equal weights would already create a two-slot collision, so t≤1−1/W≤1−1/P.

Kernel differences fit the integer range iff their coordinates lie inside the open enlarged difference box |x|<D, |y|<E, |z|<F. Project the weight-kernel lattice onto (y,z). Its index in Z² is W/gcd of the three weights, at most W. Its admissible open section is
```
|y|<E, |z|<F, |b y+t z|<D.
```
The area is nonincreasing in each coefficient separately: integrating over the other uniform coordinate gives an even nonincreasing interval-intersection function of the shift, and increasing the coefficient scales each absolute shift upward. Thus to lower-bound area replace b by 1 and t by t₀=1−1/P.

Write v=t₀ z. In the (y,v) rectangle, the allowed strip |y+v|<D removes two corner triangles, and there is no trapezoidal truncation: |D−E|≤t₀F≤D+E, since F<P and D,E≥3. Equivalently one can compute the central section by subtracting the two triangles of the rectangle with short half-widths D and E and target bound t₀F, using the unit-Jacobian map (y,v)↦(y,−y−v). Restoring the factor 1/t₀ yields
```
area / 4 = [DE − (D+E−t₀F)²/4] / t₀.
```
This is **strictly larger than P**: t₀P=P−1 and D+E−t₀F=1+F/P<2. Minkowski's convex body theorem now gives a nonzero projected lattice point in the open section, i.e. an actual kernel collision. The case where W belongs to B is identical with D and E exchanged. This rules out every competing assignment at or below P. The marked theorem supplies the exact weights and classification.

The strict argument uses the one-unit gap for **integer** weights. A continuous volume bound at b=t=1 would only give P−1/4 and would not rule out the wrong assignment. This is a finite packing result and does not presume any actual Hecke coefficients exhaust these bounds.