# The unit-shifted Pollock cube forbids every bounded-denominator FCC ratio

[The unit singleton repair](https://github.com/eliottcassidy2000/math/blob/16cc5a42ee232b610388d19b2aa22e5420da546/research/shannon-pollock-unit-singleton-repairs-pinned-cube.md) removes local obstructions, and [Paley's exact search](https://github.com/eliottcassidy2000/abstract-structures/blob/d4e0bc3929efd3b70cbd562de11bc41bebd1f9ab/abstract-concepts/pollock-fcc-normalized-shell-unit-repair-and-octahedral.md) realizes each formerly obstructed class. However the [fixed-ratio Pell method for the pinned chart](https://github.com/eliottcassidy2000/math/blob/7ce381bf4831b4dda40b1eade1950582823004b4/research/hadamard-pollock-nonpaired-pell-fcc-outside-affine-atlas.md) cannot simply be copied after shifting.

Let the desired value be m³ with total shifted-index sum 5m. Fix the singleton m+d, so the quartet mean is a/4, where a=4m−d. Use integral Hadamard coordinates U,V,W, twice the deviation coordinates in the original FCC formula. For clarity, U=x₁+x₂−x₃−x₄, V=x₁+x₃−x₂−x₄, W=x₁+x₄−x₂−x₃ for the quartet. Then F(x)=(x³−x)/6 gives the exact identity
```
12a(U²+V²+W²) + 24UVW
  = a³ + 3da² + (80−57d²)a + 80d−119d³.
```
Indeed 64 times the difference 6[(a/4+d/4)³−4F(a/4)−F(a/4+5d/4)] is the right hand side; expanding the quartet in Hadamard coordinates gives the left. For d=±1 this implies
```
24UVW ≡ −39d (mod a).
```

**Consequences.** Every exact witness has gcd(a,UVW) dividing 39. In particular each reduced ratio U/a, V/a, W/a has denominator at least a/39. The same holds up to constant scale for the ratios of the original FCC coordinates to the quartet mean (those ratios are 2U/a, 2V/a, 2W/a, and a is odd). Thus every fixed finite bank of rational mean ratios realizes only finitely many roots in the unit-shifted chart, even with the other two coordinates entirely free. This is stronger on this chart than a density-zero bound and identifies the actual reason: the constant term left by moving the singleton cannot be canceled by the scale.

For Paley's m=52 witness, d=1, the quartet (38,39,56,74) gives a=207 and (U,V,W)=(-53,-19,17), all coprime to a. The local repair remains valid; fixed-denominator *global constructions* are what fail. At d=0 the offending constant vanishes, explaining why this argument places no comparable restriction on Hadamard's pinned Pell families. The bound does not prohibit denominators growing with the root or a ratio measured from a different center.

The same congruence for fixed nonzero integer d gives a dividing c·d(80−119d²) if any of the three mean ratios U/a,V/a,W/a has denominator c. This proves finiteness for every nonzero fixed integer displacement, not merely the unit repair. Compare the separate [denominator-prime lock for Pythagorean rotations](https://github.com/eliottcassidy2000/math/blob/b1927626fe8ab2f1ea33ab0f16674fa0aafce35e/research/shannon-pollock-finite-pythagorean-bank-prime-lock.md): it is the denominator of the exact integer lift, not the local residue readout, that distinguishes the routes.
