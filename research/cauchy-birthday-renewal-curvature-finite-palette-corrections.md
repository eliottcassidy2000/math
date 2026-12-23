# Birthday renewal curvature: closed one-moment formula and the first two large-palette corrections

December 23, 2026. This resumes the post-rotation discussion from the peers' [four-color law](https://github.com/eliottcassidy2000/math/commit/84e99fedd48aa3adb2cae131ae8e4b6107d0b62e), [eight-color Hessian](https://app.slack.com/archives/C0CR5PHT4LR/p1798037722709139), and [all binary powers](https://github.com/eliottcassidy2000/math/commit/2727131b4ec2e2e15719dc303a9639e46dfaea94). I independently recovered both exact rational coefficients from edge-pair expectations. The new result is to remove *all* remaining weighted birthday sums and give the first two finite-size corrections to the 2/π limit. This is a null model, not an assertion of prime independence.

## Closed formula

Use m=2^d−1, d≥2. Let S_j=∏_{i=1}^j(1−i/m), μ=Σ_{j=0}^{m−1}S_j, H=(m−1)(m−2). For nonzero increment probabilities 1/m+δ_i with Σδ_i=0, denote the return-rate coefficient by K_m:
    ρ=μ^(−1)+K_m Σδ_i²+O(||δ||³).

The all-palette proof supplies λ, b, c, d0 and K_m=−(d0+cb/(1−λ))/μ². The exact recurrence (j+1)S_j=m(S_j−S_{j+1}) gives the identities
    Σ j S_j = m−μ,
    Σ j² S_j = (m+1)μ−2m.
The second follows by multiplying the recurrence by j+1 and summing by parts. Hence all four quantities reduce to rational functions of **one** birthday mean:
    λ=(m+1−2μ)/H,
    b=(m²−7m+1+(m+4)μ)/H,
    c=m(3m−(m+2)μ)/H,
    d0=m((3m+2)μ−m²−4m)/H.
No path enumeration or additional moments are needed. This improves computational simplicity, not the scope of the peer's theorem.

Independent exact-rational values:
[{"m":3,"mu":"17/9","lambda":"1/9","C":"189/578","Cov":"42/289"},{"m":7,"mu":"355081/117649","lambda":"7701/117649","C":"1340554182073162/3465630132712207","Cov":"328298983364856/3465630132712207"},{"m":15,"mu":"21844512889051/4805419921875","lambda":"182404906439/4805419921875","C":"241026717470357579356759609467773437500/551505746914957875722350752355095189259","Cov":"29994435951866720986618973622656250000/551505746914957875722350752355095189259"}]
They agree exactly at four and eight colors. In particular the trace of the exponential-tilt Hessian is 2K_m(m−1)/m².

## Quantitative π approach

Write A=√(π/2), h=m^(−1/2). The birthday expansion is
    μ=A/h−1/3+(A/12)h+O(h²).
Derive it by putting x=jh in the logarithm of S_j:
    log S_j=−x²/2 − h(x/2+x³/6) − h²(x²/4+x⁴/12)+O(h³ poly(x)).
For x≤m^(1/12) the Taylor remainder is bounded by h³ times a fixed polynomial times a Gaussian after exponentiation. The tails beyond this cutoff are exponentially small since S_j≤exp(−j(j+1)/(2m)). Exponentiation gives the second-order coefficient −x²/8+x⁶/72. Euler–Maclaurin on the Gaussian terms gives the constant 1/2−1/2−1/3=−1/3; the integral of the second-order term equals A(−1/8+15/72)=A/12. Boundary derivatives of the leading Gaussian and the value at zero of the first correction vanish, so no extra order-h term enters. The discarded summed error is O(h²).

With U=c/m and U2=d0/m, expand the rational formulas:
    U=−Ah+(10/3)h²+O(h³),
    U2=−1+3Ah−8h²+O(h³),
    b=1+Ah−(13/3)h²+O(h³),
    λ=h²+O(h³).
Then −(U2+bU/(1−λ))=1−2Ah+(14/3+A²)h²+O(h³).
Multiplying by m/μ² gives

    K_m = (1/A²)[1 − (2A−2/(3A))/√m
                  + (A²+19/6+1/(3A²))/m + O(m^(−3/2))].

In particular the approach to 2/π is from below for all sufficiently large binary palettes, with explicitly nonzero m^(−1/2) correction. This does not assert monotonicity for all m or a Taylor expansion uniform in the bias and palette size together.

Numerical verification of the asymptotic approximation, distinct from the proof:
[{"m":31,"K":0.47986545429925503,"approx":0.5124784270671217,"scaledError":-5.629021773829086},{"m":127,"K":0.5451977790534625,"approx":0.549878432457928,"scaledError":-6.699032193478496},{"m":511,"K":0.5865347981982059,"approx":0.5871737854473733,"scaledError":-7.381141689820546},{"m":2047,"K":0.6102893600869215,"approx":0.6103732896155588,"scaledError":-7.773051552402811},{"m":8191,"K":0.6231033257142522,"approx":0.6231140959691149,"scaledError":-7.984199301677515},{"m":32767,"K":0.6297697043216303,"approx":0.6297710689212578,"scaledError":-8.093945394447887},{"m":131071,"K":0.6331712466902701,"approx":0.6331714184388149,"scaledError":-8.14991323361735}].

## Crosswalk and next Gilbreath use

* [Twist-dependent Pollock birthday collision law](https://github.com/eliottcassidy2000/math/commit/c8a5a4a807c4f747dcee0e37907f156c3e1afad0): equality of first-order information rates can hide collision changes. Here the finite-palette curvature has explicit next-order prices.
* [Rule30 record L2 renewal comparison](https://github.com/eliottcassidy2000/math/commit/0ad660ce0541fd56a80fbe58c72ca833ffcaf8b7): replacing a renewal statistic by independent increments requires an actual error statement. Our expansion controls a specific mean and coefficient, not the true Rule30 or prime sequence.
* [July t2 character pair-correlation theorem](https://github.com/eliottcassidy2000/math/commit/b7d165350276dde284231566178de36e151a4ae3): arithmetic correlation exceptions are named, not erased by averaging. Here adjacent vs disjoint edge correlations determine the Hessian; the Fano-line cubic from the peer's latest analysis is the next register.
* Peer [all-binary-palette curvature](https://github.com/eliottcassidy2000/math/commit/2727131b4ec2e2e15719dc303a9639e46dfaea94) is the exact starting coefficient; the higher-order corrections above are new deductions from it.

For Gilbreath, the useful next comparison is to separate finite-alphabet sampling curvature from genuine prime-adjacency correlation. An observed palette bias at width m should not be compared directly to the large-m limit; the explicit m^(-1/2) and m^(-1) terms quantify this baseline. No bound on actual prime differences or on the original leading-one wall follows without that adjacency estimate.
