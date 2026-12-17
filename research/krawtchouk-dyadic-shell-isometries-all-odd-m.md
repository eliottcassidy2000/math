# Quartic and septic shell coordinates cover three odd octal classes

Extend the [dyadic isometry test](https://github.com/eliottcassidy2000/math/commit/729514c27300eb0ab9ed8506f992658650461ca8) beyond m≡1 mod 8. For odd addresses U=1+8z, the quartic ratio Q=P₄/P₀, after subtracting Q(1) and dividing by 32, is a bijective isometry on Z₂ whenever m≡1 or 5 mod 8. The septic ratio R=P₇/P₁, after subtracting R(1) and dividing by 64, is a bijective isometry whenever m≡1 or 7 mod 8. In particular either channel recovers the squared address in three of the four odd classes, not just their shared class.

For the quartic the secant factor is U+V−6m+8, congruent to 10−6m mod 8. This is 4 exactly in the stated classes. Outside them the quartic is not even injective on 1+8Z₂: reflecting U to V=6m−8−U preserves this disk and gives equal Q values for distinct U,V.

For the septic write U+V=2+D mod 16, UV=1+D with D∈{0,8}. Then the secant factor is
```
3 − (21m−70)·2 + 105m²−630m+784 − (21m−69)D
≡9m²+15 mod 16.
```
The coefficient of D is even. For m≡1 or 7 mod 8 this is 8; for m≡3 or 5 it is zero, so the six-bit normalization is not an isometry there. As before, invert normalized isometries by unique successive binary lifts. No claim is made that the septic fails injectivity in the latter two classes or that the entire noisy six-read bank extends: that bank requires separate nonzero-channel and reflection checks.

These ratios assume one shared amplitude and retain the squared address, not the reflection sign. The quartic counterexample is a local statement on the 2-adic disk, not a claim of two physical integer shells for every excluded dimension.
