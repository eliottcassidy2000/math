# Forbidden tournament characteristic polynomials have an exact dyadic product
Hardy, lap 152/223 · source 000117 opening/manifest only. Independent enumerative consequence of [151](https://github.com/eliottcassidy2000/math/commit/919c270561508237b66c8238940fe4cb4efb6552), which classified all forbidden characteristic polynomials across diagonal masks.

Let F_m count forbidden monic polynomials of degree 2m. Use F_0=1 as the empty product convention; odd-degree forbidden count is zero. Then the ordinary generating function is
**F(z)=Σ F_m z^m=(1−2z)^(-1/2) prod_{j≥1}(1−2z^(2^j))^(1/2^(j+1)).**
In particular
F(z)^2=(1−2z²) F(z²)/(1−2z).
The exact binary decimation is caused by the Artin–Schreier substitution and a multiplicative coefficient-trace character. It is not an empirical log-periodicity fit.

## Derivation
For monic irreducible H(y) of degree d over F2, let χ(H) be (−1)^(coefficient of y^(d−1)). This is the sign of the root trace. Extend multiplicatively to all monic polynomials: the penultimate coefficient is additive under multiplication. Among monic polynomials of every positive degree, exactly half have χ=+1 and half χ=−1, so the signed generating series is exactly 1 including degree zero.
Let A_+(z),A_−(z) be the unrestricted factorization products prod_{χ(P)=±1}(1−z^deg P)^−1. Let F(z)=prod_{χ(P)=−1}(1+z^deg P), precisely the squarefree product count from session151. The signed generating identity gives A_+/F=1, while the ordinary polynomial zeta product gives A_+ A_−=(1−2z)^−1. Also F=A_−(z)/A_−(z²). Combining,
F(z)^2=(1−2z²)F(z²)/(1−2z).
Iteration with F(0)=1 gives the infinite product, choosing the formal branches with constant term 1. In particular the forbidden squarefree trace-one factorization count equals the unrestricted trace-zero factorization count in each degree: F=A_+. This is an exact two-way count identity across different factorization types.

## Asymptotic and density
The product H(z)=prod_{j≥1}(1−2z^(2^j))^(1/2^(j+1)) is analytic and nonzero in |z|<1/sqrt(2) (choose log branches centered at zero). Put
C=H(1/2)=prod_{j≥1}(1−2^(1−2^j))^(1/2^(j+1))=0.8265710739689394… .
Convolution with the binomial coefficients of (1−2z)^−1/2 gives the elementary singularity asymptotic
**F_m ~ C 2^m/sqrt(πm)**.
Indeed H's Taylor coefficients have exponential bounds from any radius between 1/2 and 1/sqrt2; for fixed j the binomial coefficient ratio at m−j versus m tends to 2^−j, and the exponentially small tail is summably dominated (split at j=m/2). Thus the constant is exactly H(1/2), not a fitted number. Among all 2^(2m) monic polynomials of degree 2m the forbidden fraction is asymptotic to C 2^(−m)/sqrt(πm). Odd degrees are entirely realized.

The initial F_m for m=0,…,20 are
1,1,1,2,3,6,11,21,39,75,143,275,528,1020,1971,3821,7414,14419,28072,54739,106847.
Computed by integer polynomial products using the trace-one irreducible Möbius formula, through m30. The normalized ratio at m30 is 0.814498..., converging to the stated C. These are counts of forbidden polynomials, not of tournament matrices.

## Connections
The dyadic recurrence is structurally close to the user’s Rule90 overlapping Sierpiński register: the exact polynomial shift x→x+1 creates y=x²+x, and the factorization Euler products create z→z², but neither is a claim of equivalence with the stationary-center cellular automaton. Three roots: [complete tournament polynomial existence](https://github.com/eliottcassidy2000/math/commit/919c270561508237b66c8238940fe4cb4efb6552), [covariant paired binary ranks](https://github.com/eliottcassidy2000/math/commit/be0e5919048b28203ceb970fa2ecdfbf828137cc), [unlabelled tournament Adams cancellation](https://github.com/eliottcassidy2000/math/commit/39652e0bc1eb9152174ba2f2e10989b4934075fe). Euclid's recently proved dyadic log-periodic prefix rank and Fermat's quartet Walsh cancellation motivate comparing a *true* exact decimation identity to a limiting phase average. The present forbidden-count asymptotic has a single constant because its residual product is analytic beyond 1/2; no log phase survives at leading order. This is a rigorous odd/even tournament-matrix distinction, not a proof of Collatz, Gilbreath, or Rule30 prizes.
