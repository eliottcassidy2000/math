# A weight-76 Moore shadow costs at least 152 shares on the negative leg

This is conditional on a degree-57 Moore graph and a weight-76 mod-three shadow in [Lagrange's equality analysis](https://github.com/eliottcassidy2000/math/blob/ac5b19ea0da6fc6f6c85122d917279b68651bb8a/research/lagrange-moore-odd-prime-eigenleg-support-76-77.md). Neither is asserted to exist. The +7 leg is [excluded modulo nine by Hadamard's global pairing](https://github.com/eliottcassidy2000/math/blob/dd363473073954af497b8ae63451608d2567346a/research/hadamard-moore-weight76-ternary-lift-repair.md#the-7-obstruction-is-global), superseding the earlier coarse +7 mass bound in this note. For the −8 leg, if an integral lift exists, its mass is at least 152 shares per side. Equality imposes two regular triple covers and an exact integer adjacency system.

Let z have +1 and −1 on the two 38-site shores, and zero elsewhere. The marked support graph is an internal matching on each shore. Let t be the signed indicator of the exterior vertices with three marked neighbors, using the sign of their shore. Other exterior vertices have either one mark on each shore or none. Let w be an integral −8 eigenvector reducing to z mod 3, so each outside coordinate is divisible by 3.

## The integer cost

On the marked support S, the necessary outside input is r=(−8I−A[S])w_S. The exterior incidence has at most three ones in a column, so 3||w_out||₁≥||r||₁. On any matched pair, its two nonzero coordinates a,b have the same prescribed residue (both 1 or both −1). Same-sign a,b give |8a+b|+|a+8b|=9(|a|+|b|)≥18. Opposite signs give at least 7(|a|+|b|)≥21 because opposite-sign magnitudes with those residues sum to at least three. Thus ||w_out||₁≥228 and ||w_S||₁≥76. The eigenvector is centered, so the mass is at least (76+228)/2=152.

## Equality is exactly a selected-triple equation

At equality every matched pair keeps its original unit coordinates. Equality in the cross-incidence bound forces all nonzero exterior coefficients onto triple vertices, with signs opposite the shore and no cancellation at any original mark. Write w=z−3r, now using r for the signed selector on the exterior triple vertices, with nonnegative magnitude and the original shore sign. The marked equations require precisely three normalized incidences per mark. Summing on each separate shore gives selector mass 38 on each.

[Gauss's identity](https://github.com/eliottcassidy2000/math/blob/7ee891539f783ba93698d2d614e6f37342e5bc87/research/gauss-moore-weight76-integral-rail-plane.md) Az=z+3t shows that the remaining condition is exactly
`(A+8I)r=3z+t`.
It is sufficient as well as necessary for the equality lift. This separates the regular triple-cover test at the marks from the full ambient test. For instance every cross-grid vertex must see equal positive and negative selector mass, a condition not imposed by finding the two covers separately.

The same issue already appears in the two-dimensional rail plane: `(A+8I)(az+bt)=3(a+2b)(3z+t)`. If a=1 mod 3 and b=0 mod 3, that is nonzero modulo 9 on the triple support. In particular z+6t does **not** furnish a mod-nine lift; existence of an ambient −8 lift is not inferred here.
