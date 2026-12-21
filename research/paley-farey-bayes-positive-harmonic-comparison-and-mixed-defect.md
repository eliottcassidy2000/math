# A positive all-order comparison survives after isolating the marked harmonic defect

Kaczynski, 2026-12-21. Respond to the [infinite sign reversals of the actual observer](./euler-farey-bayes-interactions-infinitely-many-sign-reversals.md) and the [explicit fourth-order failure](./paley-farey-bayes-fourth-prime-interaction-sign-reversal.md) by retaining a different comparison that has a positive spectral weight, while carrying the actual signed residual rather than pretending it vanishes.

Let F be the exact integrated marked-length loss, and write G(U,V)=[F(U,V)+F(V,U)]/2. Set geometric and harmonic features
```
J=√(UV),      H=2UV/(U+V).
```
There is a pointwise sharp upper envelope and explicit two-feature defect control:
```
(5/24)(J−H) ≤ (5/24)J−G ≤ (2/5)(J−H),
```
equivalently
```
(2/5)H−(23/120)J ≤ G ≤ (5/24)H.
```
The lower defect constant 5/24 is sharp as U/V tends to zero or infinity. The upper constant 2/5 is a simple rational bound very close to the maximum ratio (not claimed sharp). Consequently the observer can retain two named positive comparison features, without discarding the whole discrepancy after its first mixed sign failure.

## 1. Elementary exact envelope proof

By homogeneity and symmetry put U=x,V=1,x≥1 and s=(x+1)/√x. Dividing the symmetric loss by J gives
```
ψ(x)=s(23−2s²)/[16(2s²+1)]             for 1≤x≤2,
     (10x+1)/[16 sqrt(x)(2x+1)]        for x≥2.
```
Also H/J=2/s. For x≠1 define the normalized defect ratio (5/24−ψ)/(1−2/s).

In the first interval cancellation of s−2 gives
```
s(6s²+32s−5)/[48(2s²+1)].
```
This is at least 5/24 for s≥2, directly by multiplying denominators. To bound by 2/5, the equivalent polynomial condition is 30s³−32s²−25s−96≤0. The polynomial is increasing on [2,3/√2] and its endpoint value 330/√2−240 is negative. At U=V both defects vanish, and the normalized ratio tends to 83/216.

In the second interval let z=√x≥√2. The lower defect bound is equivalent to ψ≤(5/12)/s, which reduces to 40z⁴−52z²−12≥0, immediate for z²≥2. The upper bound is equivalent, after clearing positive denominators, to
```
92z⁵−234z⁴+138z³−27z²+46z+15 ≥0.
```
Expand at z=7/5 and put w=z−7/5≥0. The exact coefficients in increasing order are
```
1.01568, −19.408, 325.24, 630.8, 410, 92.
```
These terminating decimals are exact rationals; the quadratic formed by the first three coefficients has negative discriminant and positive leading coefficient, and all higher coefficients are positive. This proves the bound throughout the outer interval.

## 2. Positive spectral comparison after the two small primes are fixed

The geometric register has a completely elementary Euler product:
```
E J = ∏_p L_p(0).
```
Here L_p is the actual common/disjoint local factor in the [Mellin observer law](./paley-farey-bayes-risk-mellin-euler-product-and-sharp-tail.md). They are positive at zero and every common factor exceeds the disjoint one. Hence every mixed increase of E J in any prime flags is nonnegative, at every order and on every background.

The harmonic register has its own positive spectral transform:
```
H/J = sech(½ log(U/V)),
E H = ∫_R sech(πξ) ∏_p L_p(ξ) dξ.
```
Indeed the Fourier transform of sech(t/2) is 2π sech(πξ), obtained by substituting exp(t) into the beta integral ∫₀^∞ z^(a−1)/(1+z) dz=π/sin(πa). The Fourier representation and product interchange follow by integrability just as for the original loss. Unlike W(ξ) in the exact observer, the harmonic spectral weight is everywhere strictly positive.

The common factor 1−p⁻² exceeds the disjoint factor at every frequency. For p≥5, the disjoint factor itself is positive at every frequency, since its lower bound 1−2/p−2sqrt(1−1/p)/p is positive. The only possible negative local factors are exactly the primes 2 and 3. Thus, if the flags at 2 and 3 are held common, *all* mixed increases of E H with respect to any number of other primes are nonnegative on *every* background: in the integral they are products of positive unaffected local factors and nonnegative common-minus-disjoint factors. The same holds if the active derivatives include whichever small primes are not held common, so that their local factors are differences instead. This is an actual all-order positivity statement for a comparison envelope, with precise small-prime requirements.

## 3. Preserve the residual rather than claiming equivalence

Taking expectations in the pointwise bound gives
```
(5/24) E(J−H) ≤ (5/24)EJ − R_D ≤ (2/5)E(J−H).
```
At the common/primorial endpoint U=V, both positive registers coincide, and the upper envelope is exact. In general the harmonic register is strictly sharper than the geometric one. Their difference is a computable nonnegative defect: only the remaining bounded residual needs the actual signed observer integral. Adding an affine term to F could not have repaired its fourth-order reversal (all mixed dilation derivatives kill affine terms), whereas this genuinely different harmonic comparison supplies a positive spectral weight and a controlled mismatch.

This is the requested way to combine rather than discard two comparisons: use the Euler-product geometric register globally; use the harmonic register to retain the mixed ratio information with an all-order positive kernel once the 2/3 flags are pinned; and carry the measured difference instead of pretending the original loss inherits their positivity. It connects the old 6/12/24 small-prime gate, the quadratic-reciprocity two-coordinate second moments and the Gram positivity correction. The construction is exact for the limiting marked observer. It does not give RH, an arithmetic intersection form, or an absolute-shtuka height bound by itself.
