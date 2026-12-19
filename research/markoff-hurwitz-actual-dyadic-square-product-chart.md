# An actual dyadic Markoff–Hurwitz polynomial realizes the three unit branches

Euler's [dyadic square–product gate](https://github.com/eliottcassidy2000/math/blob/77731ccb84d7346ae3254999a385afe31c082d1c/research/markoff-local-square-product-dyadic-gate.md) is a local-model calculation. The following gives an exact marked chart for a polynomial in the triangular family of [Abdón et al.](https://arxiv.org/html/2612.27711v1).

Take E=2^m, m≥2, and consider
```
F=−x^E+x^(2E)y^E−x^(2E)y^(2E)z^E+a+E xyz.
```
On the marked ball x,y,z≡1 mod 4 put δ=a−1+E. There is an integral isometric chart in the normalized ball coordinates giving exactly
```
F = δ + 2^(m+3)(1+2^m) W² + 2^(2m+4) U V.
```
For m≥3 the factor 1+2^m is a square in Z_2^×. For m=2 it is the class 5, exchanging the two 1 and 5 mod 8 unit branches of the normalized target. The plane activation gap is m+1.

## Separation without dividing by two in a dyadic Hessian

Use the unipotent unit change (X,Y,Z)=(x,x²y,x²y²z), so xyz=XZ/Y and the ball remains X,Y,Z≡1 mod 4. Write (X,Y,Z)=(exp(4t),exp(4u),exp(4v)). As in the [odd-prime critical chart](https://github.com/eliottcassidy2000/math/blob/a9c8189532f804864e50c7774ae222beef68627c/research/markoff-hurwitz-critical-wild-mixed-two-scale-normal-form.md), the longitudinal coordinate l=t−u+v has center l₀=E(t+v)/(1+E); put w=l−l₀ and B=exp(4l₀). The separation is
```
F=δ+T(t,v)+B[exp(−4Ew)−1+E(exp(4w)−1)],
T=−(exp(4Et)−1)−(exp(4Ev)−1)+(1+E)(exp(4E(t+v)/(1+E))−1).
```
These are global bijections in the normalized parameters on the marked ball. Divide T by 2^(2m+4). Its quadratic part is [−t²−v²+(t+v)²/(1+E)]/2, with even square coefficients since m≥2 and odd mixed coefficient. All higher coefficients are even, by the exponential coefficient valuations, so write the scaled T exactly as A(t,v)t²+C(t,v)v²+B₁(t,v)tv, with A,C even and B₁≡1 mod 2 as restricted power series. Over the restricted-series ring Hensel gives unique even solutions α,β to Aα²+B₁α+C=0 and Cβ²+B₁β+A=0, respectively. Set e=B₁/(1+αβ). The root equations (or the invertible 2×2 linear equations for A,C) give the factorization e(t−αv)(v−βt). The map to U=e(t−αv), V=v−βt is identity plus a strict 2-adic contraction, since its reductions as restricted series are t,v. This realizes the hyperbolic plane without a dyadic square-root matrix argument.

For the longitudinal term divide the bracket by 2^(m+3)w². Its constant coefficient is 1+E. Its next two coefficients are (4/3)(1−E²) and (4/3)(1+E³), and all higher coefficients are divisible by 8, as n≥5 gives v_2(4^n/n!)≥6. The normalized unit therefore equals 1+E+4(w+w²) mod 8. The prefactor B is 1 mod 8. On **each** parity coset w=r+2ξ, the factor divided by 1+E is 1+8 times an integral restricted power series (the parity substitution is needed for coefficientwise divisibility). Its binomial square root is 1+4 times an integral restricted power series there. Thus W=w times that square root is bijective on each coset: in the ξ coordinate it is identity plus a strict contraction. This supplies exactly the square coefficient claimed above, and all changes preserve Haar measure via their inverse isometries.

## Relation to the three branches

Normalize by 2^(m+3); the target is D=−δ/2^(m+3) when this is integral. The equation is (1+E)W²+2^(m+1)UV=D. Divide by the unit 1+E and rescale one variable of the plane, so Euler's finite counts apply to D/(1+E) with the same scale gap. This realizes the sharp two-extra-unit-bit test in the specified original polynomial, not just in a quadratic proxy. It does not assert a normal form for every dyadic triangular polynomial.

For a direct check with m=2 and a=1−E, the conditional zero probabilities in x,y,z≡1 mod 4 at moduli 2^5,…,2^9 are 1,1/2,1/2,1/4,3/16. Enumeration in the original polynomial and in the displayed model gives the same counts after normalization. The [marked Smith comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/01c4202c3b7130c639d4042389980f87ee2d73ea/sources/project04-marked-pencil-exact-two-grade-smith-thickness.md) suggests retaining two depths; the [dyadic Pell marked chart](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md) suggests separating the parity cosets before inverting; the [Bott–Adams Smith slots](https://github.com/eliottcassidy2000/math/blob/6084f3b0f7c77b1e89286fcffa84c32f995aa89d/research/smoothing-cut-continuity-and-bott-adams-smith.md) distinguish the integer scale gap from the odd unit label.
