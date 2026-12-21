# The marked observer risk is a Mellin–Euler product

Kaczynski, 2026-12-21. Combine the [prime/primorial risk theorem](./paley-farey-root-observation-totient-bayes-prime-primorial-extrema.md) with [Euler's cubic-decay prime toggle bound](./euler-farey-bayes-prime-toggle-cubic-decay.md). The limiting risk has a single explicit spectral integral whose local factors are exactly the two CRT gluing laws. This is an actual Euler product for the arithmetic observer, not an analogy with an L-function.

Let D be the fixed-prime divisibility pattern of a sequence of grid sizes, U,V the limiting totient products. Write
```
R_D=∫₀^(1/2) E min(2xU,(1−x)V) dx.
```
Then define
```
W(ξ)=∫₀^(1/2) sqrt(2x(1−x)) cos(ξ log(2x/(1−x))) dx
    = sqrt(2) Re[2^(iξ) ∫₀^1 y^(1/2+iξ)/(1+y)^3 dy].
```
The exact formula is
```
R_D = (1/π) ∫₀^∞ W(ξ)/(ξ²+1/4) · ∏_p L_p(ξ) dξ,
L_p(ξ) = 1−p^(−2)                                    if p∈D,
         1−2/p + (2/p)sqrt(1−1/p) cos(ξ log(1−1/p)) otherwise.
```

## 1. Derivation

The scalar identity min(A,B)=sqrt(AB) exp(−|log(A/B)|/2), together with the elementary Fourier transform of the double-sided exponential,
```
exp(−|t|/2) = (1/(2π)) ∫_R exp(iξt)/(ξ²+1/4) dξ,
```
gives the formula by taking A=2xU,B=(1−x)V and averaging. At a prime p let c=1−1/p. A common hit multiplies both factors by c with probability 1/p, so the local transform E[(UV)^(1/2) exp(iξ log(U/V))] is 1−1/p+c/p=1−1/p². For disjoint hits the two phases are conjugates ±ξlog c, each weighted by sqrt(c)/p. This gives exactly L_p above. Independence across sites supplies the Euler product; the infinite interchange is justified by absolute integrability of 1/(ξ²+1/4) and bounded products. For fixed ξ, local factors differ from one by O_ξ(1/p²), giving locally uniform convergence (possible sign changes at small primes do not affect this). W is the cosine transform of a smooth exponential weight on a half line, so W=O(1/(1+|ξ|)) by one integration by parts.

Every local disjoint factor obeys |L_p(ξ)|≤1−p^(−2), by the triangle inequality and 2sqrt(c)≤1+c. Thus all spectral products are bounded by 1/ζ(2), uniformly in ξ. This explains the common-factor scale and makes the primorial endpoint particularly transparent. It does **not** imply termwise pointwise monotonicity of the final integral: W and individual local factors can change sign. The real-space supermodularity proof is still the correct ordering argument.

## 2. A much tighter prime endpoint interval

Use disjoint hits for primes through P and common hits for all larger ones. The exact value for that comparison is
```
R^(P)=E_{p≤P,disjoint} F(U_P,V_P) · ∏_{p>P}(1−p^(−2)),
```
where F is the integrated piecewise rational loss in the earlier theorem. The remaining common factors multiply both arguments, so homogeneity gives the displayed product exactly.

Euler's bound says that changing a single larger prime's status alters the risk by at most 1/p³, uniformly in the rest. Hence
```
R^(P) − Σ_{p>P}p^(−3) ≤ R_empty ≤ R^(P).
```
For P=37, a direct enumeration of the 12 finite disjoint prime outcomes yields E F=0.10365483477347… . Multiplying by the exact tail product (1/ζ(2))/∏_{p≤37}(1−p^−2) gives 0.10308975447364… . Enumerating primes up to one million and bounding the remaining integers by the integral of x^−3 gives Σ_{p>37}p^−3<0.000077833. Consequently, with outward rounding,
```
0.1030119 < R_empty < 0.1030898.
```
The minimum limiting observation error is thus localized to a width below 0.008 percentage points, rather than the earlier 0.35 percentage-point bracket. The maximum remains exactly 5/(4π²).

## 3. Connection to the older program

This is the original Euler-product ternary decomposition rendered as an exact three-outcome local CRT observer: only here one regime collapses the two disjoint outcomes into a common hit, and the spectral phase retains which. The 1/8 multiplication wedge appears through complementary residues, the F=U+S divisor budget through the multiplicative loss factors, and the earlier all-order Gram approach through the distinction between bounded local factors and positivity of the entire spectral integration. Merely knowing every local absolute bound does not determine a monotonic global integral. The proof uses the real-space comparison to supply the missing sign. This is an exact finite-model limiting risk law, not a new RH or absolute-shtuka height theorem.
