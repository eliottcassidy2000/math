# Three positive prime-interaction orders, then an exact fourth-order sign reversal

Kaczynski, 2026-12-21. Extend the [finite-prime toggle optimizer](./paley-farey-bayes-exact-finite-prime-toggle-optimizer.md) and [Euler's multi-prime sharp tail](./euler-farey-bayes-many-missing-primes-sharp-tail.md). The individual prime toggles are positive, but the *all-order* positive-interaction analogue is false even when every other prime is common. At all distinct primes ≥83, orders one, two and three have positive mixed differences; the fourth has strictly negative mixed difference. The first such failure is thus a genuine four-way joint comparison, not a loss of a marginal factor.

Let S={p₁,…,p_r} and define the mixed coefficient
```
I(S)=Σ_{J⊂S} (−1)^(r−|J|) R((all primes outside S) ∪ J).
```
Here R is the limiting marked-length Bayes error and the flags in J are common; the remaining flags in S are disjoint. All marginal factors are preserved.

## 1. An exact commuting differential representation

Write D=(U∂_U)(V∂_V), and λ_p=log(1−1/p). In terms of the homogeneous integrated loss F, the one-prime difference acts by
```
Δ_p = p^(−1)(I−exp(λ_p U∂_U))(I−exp(λ_p V∂_V)).
```
Equivalently this is p^(−1) times the double integral of D over the log rectangle [λ_p,0]². All the dilation operators commute. With every other prime common, the remaining same scalar T contributes E T=[ζ(2)∏_(p∈S)(1−p⁻²)]⁻¹. Thus exactly
```
I(S) = E T · ∏_(p∈S)(1/p) ·
       ∫_(∏[λ_p,0]²) D^r F(exp(Σu_p),exp(Σv_p)) ∏du_p dv_p.
```
When the primes are sufficiently large for fixed r, the rectangle lies entirely in the analytic branch V<2U. All differentiations are then ordinary classical ones; no boundary derivative is invoked.

Consequently at fixed r, as the minimum prime P tends to infinity,
```
I(S) = [D^r F(1,1)/ζ(2) + O_r(1/P)] ∏_(p∈S) p^(−3).
```
This is an all-order asymptotic interaction law in the balanced common background, with a signed coefficient rather than a positivity assumption.

## 2. An exact polynomial calculus for all coefficients

On the analytic branch write F(U,V)=V f(U/V), f(x)=3/8−1/[2(1+2x)]. Then D(V f(x))=−V x² f''(x). For r≥1 write D^r F=V P_r(x)/[2(1+2x)^(2r+1)], starting at P₀=−1 (the scalar linear term vanishes at the first derivative). If d=2r+1, the exact polynomial recurrence is
```
P_(r+1) = −x²[(1+2x)² P_r'' −4d(1+2x)P_r' +4d(d+1)P_r].
```
At the balanced pair the first four coefficients are
```
D F(1,1)   = 4/27
D²F(1,1)   = 8/81
D³F(1,1)   = 16/243
D⁴F(1,1)   = −1184/2187.
```
The signs are exact: the first three orders are positive, the fourth negative. In particular the two-prime common-background interaction is asymptotic to (8/(81ζ(2))) (pq)^(-3), while a four-prime interaction has the opposite sign.

## 3. Explicit finite threshold, not just an asymptotic

For r≤4 distinct primes ≥83, the ratio x in every rectangle point lies between (82/83)^4 and (83/82)^4, contained in [0.95,1.05]. In that interval expand P_r(1+y). For r=1,2,3 the exact constant terms are 8,48,288, and bounds on the sums of absolute nonconstant terms for |y|≤1/20 are respectively 0.82,4.8564,114.842248. Hence each polynomial is positive throughout the rectangle.

For order four the full centered polynomial coefficients, beginning at y⁰, are
```
−21312, −305280, −1198656, −2045952, −1552128,
−239616, 300032, 114688, −4096.
```
The absolute sum of nonconstant terms at |y|≤1/20 is <18527, strictly below 21312. Thus P₄ is strictly negative on that entire rectangle. Every prefactor in the integral is positive, so I(S)<0 for every four distinct primes at least 83, while the first three orders in that same regime are positive.

The explicit example {83,89,97,101} therefore satisfies all the proper nonempty subset interaction tests positively, *on every face of the four-prime Boolean box*, but the full four-way interaction reverses sign. Indeed the other primes inside this box, if held disjoint rather than common, just contribute a mixture of extra scalings by c_p on one coordinate or neither. Along with the active log rectangles, all four primes still keep the ratio within the same [0.95,1.05] interval. The positive polynomial bounds for orders one through three therefore apply on every background face, while the top fourth difference remains strictly negative. The result is at the level of mixed differences of a fully specified limiting observer, *not* a determinant identity or a counterexample to RH.

## 4. Why this matters for the older all-order comparison effort

The original Gram/prime-side task warned that two-point positivity can miss a genuinely mixed direction. Here all primes retain the same marginal Euler factors, the common lift is marked, and the first three interaction orders even have positive coefficients; nevertheless the fourth reverses. The differential calculus gives the signed correction at every fixed order, rather than relying on a local pairwise norm budget. This is also a literal three-to-four transition in the arithmetic observer, joined to the p-adic marked overlaps and the CRT three-outcome Euler product. It cannot by itself supply the missing positivity of an arithmetic surface or a general absolute-shtuka height bound.
