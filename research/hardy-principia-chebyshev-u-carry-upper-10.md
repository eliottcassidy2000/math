# Chebyshev-U exterior kernel: cubic upper constant below 10

For the unrestricted signed integer carry model, **limsup L_min(r)/r³ ≤ 10**. The kernel calculation gives the stronger implicit bound C_U, the unique positive solution of
```
(1/π) Σ_(m≥1) (4τ/C_U)^m / (m (2m)!) = 1,
τ=log(17)/log(81/64).
```
This is a sufficient upper bound, not the leading constant and not a pinned-phase result.

The moving-average lift follows [the companion proof](hardy-principia-smoothed-carry-cubic-upper-21.md), independently found by Neményi and others; compare [Gauss's exterior Legendre proof](https://app.slack.com/archives/C0CR5PHT4LR/p1797903413286219) and [Euclid's limiting constant](https://app.slack.com/archives/C0CR5PHT4LR/p1797903438195149). Replace their Legendre kernel by the Chebyshev polynomials of the second kind. The weight cancels the endpoint growth on the **integration side** of the kernel.

Keep the same ramp through its first zero s, b=17^r, a tail grid spanning M=ceil(Cr³), and q the adjoint fixed-window average of a test polynomial p of degree <r. Use [the exterior kernel proof](hardy-principia-exterior-legendre-carry-upper-14p8.md) for the elementary trapezoid estimate ∫|q|≤(1+O(1/r))Σ_grid|q|, the lower-order replacement p→q on the ramp, and the negligible exterior geometric tail. These estimates do not depend on using Legendre for the main ramp bound.

Under the affine coordinate x∈[−1,1] on the tail interval, U_k(cos θ)=sin((k+1)θ)/sin θ. Sine orthogonality gives the reproducing formula with weight √(1−x²), and pointwise |√(1−x²) U_k(x)|≤1. Thus at distance u to the left of the interval,
```
|q| ≤ (4/(π M)) ∫_tail |q| · Σ_(j=1)^r sinh(jη)/sinh η,
η=arcosh(1+2u/M).
```
The sum at η=0 is defined by continuity. This is an exact inequality: the normalization is 2/π in x coordinates and the Jacobian supplies 2/M.

For u=rv and v in a fixed compact interval, rη→x=2√(v/C) uniformly, and the Riemann sum gives r^(-2)Σ sinh(jη)/sinh η → ∫_0^1 sinh(zx)/x dz=(cosh x−1)/x², uniformly including v=0. For example write sinh(jη)/sinh η = j·sinhc(jη)/sinhc(η), with continuous sinhc(0)=1. The ramp has heights at most b and s+1≤tr eventually for each t>τ. After summing in u, the main normalized demand is at most
```
4/(π C) ∫_0^t (cosh(2√(v/C))−1)/(2√(v/C))² dv + o(1)
 = (2/π) ∫_0^(2√(t/C)) (cosh x−1)/x dx + o(1)
 = (1/π) Σ_(m≥1) (4t/C)^m / (m (2m)!) + o(1).
```
For any C>C_U choose t>τ close enough and A<1 above the series bound, then K fixed with A(17+128/K)<17. Convex separation produces the smoothed real tail with exact prescribed moments, and the original integer Hasse-quotient rounding moves the digits by o(b) and keeps support. Total length is Cr³+O(r).

For C=10 take t=301/25 and use π>3: the rational sum before division by π is below 2.95. Indeed 4t/C=602/125, and after term 5 the ratio is <1/20, so bound the remainder by twice term 6. This fits A=399/400, K=8192. The exact root assertion follows by strict monotonicity in C. There is no claim that the sine envelope is optimal: it charges all harmonics at their separate maxima even though they are evaluated at the same θ.

Archive transfer: the [dyadic wedge's isolated shell pivots](https://github.com/eliottcassidy2000/math/blob/0de1615015decdc5f46f7997b9b376a1173bc35e/05-knowledge/results/hardy_full_dyadic_wedge_closed_binary_rank_20261211.md) price a transformed derivative instead of raw entries; the [27-state seam quotient](https://github.com/eliottcassidy2000/math/blob/0de1615015decdc5f46f7997b9b376a1173bc35e/05-knowledge/results/fermat_64_seam_tilings_27_frobenius_catalan_20261212.md) reminds us to check both zero joins separately; the [mod-1613 marginal-mode example](https://github.com/eliottcassidy2000/abstract-structures/blob/main/research/hardy-ramanujan-and-ph.md) motivates taking the supremum on the full test space, including its constant mode. These are proof-design analogies, not equivalences.
