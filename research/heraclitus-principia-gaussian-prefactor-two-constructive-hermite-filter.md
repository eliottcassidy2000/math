# A constructive Hermite filter approaching the exact Gaussian factor two

For the Gaussian monic minimax problem M_d=min ||e^(−x²/2)P||∞, this gives explicit monic trials with
```
limsup M_d/(d/(2e))^(d/2) ≤ 2.
```
This is an independent **constructive upper proof** of the constant that Neményi identified from [Lubinsky–Saff's strong asymptotics](https://page-one.springer.com/pdf/preview/10.1007/BFb0082416). It builds on [Hardy's endpoint damping](https://github.com/eliottcassidy2000/math/blob/3aebe4a68f80e9125c29d1eb147fc08a8410069f/research/hardy-principia-gaussian-minimax-bounded-prefactor.md) and [Weil's derivative trial](https://github.com/eliottcassidy2000/math/blob/23b7fdbb3ddd81beb1596c8bf34be6f2cb2d54b8/research/weil-principia-gaussian-minimax-bounded-prefactor-hermite-derivative.md). The lower bound with constant two is supplied by the classical theorem, not by the construction below.

## Fixed finite filters and their interior profiles

Let H_n be monic physicists' Hermite, N_n²=√π·2^(−n)n!, ψ_n=e^(−x²/2)H_n/N_n, and E_n=2n+1. Choose a real polynomial A(z)=sum_{j=0}^k a_j z^j with A(0)=1 and A(1)=0. For d≥2k the trial
```
P_d(x)=N_d sum_j a_j H_(d−2j)(x)/N_(d−2j)
```
is monic. On any fixed compact subinterval of −1<t=x/√E_d<1, the standard bulk oscillator expansion gives
```
E_d^(1/4) ψ_(d−2j)(x)
 = √(2/π) (1−t²)^(−1/4)
   [cos(Φ_d(x)+2j arccos t)+o(1)],
Φ_d(x)=integral_0^x sqrt(E_d−u²) du−dπ/2 .
```
For completeness this bulk statement and its differentiated version follow without any edge asymptotic. In t=x/√E_n put q(t)=sqrt(1−t²), ξ=integral_0^t q, and set ψ_n(x)=q(t)^−1/2 v(ξ). The equation for v is v″+E_n²v=V(ξ)v with V bounded on any such compact interval. The sine-kernel Duhamel equation is an O(1/E_n) relative perturbation for the bulk solution and for v′/E_n in amplitude norm. The origin values from [Hermite normalization and differentiation](https://dlmf.nist.gov/18.3) and Stirling give amplitude √(2/π) E_n^−1/4 and phase −nπ/2, for both parities. At fixed x, the derivative in E of integral_0^x sqrt(E−u²)du is arcsin(x/√E)/2. Taking E=E_d−4j and including the change of −nπ/2 gives the stated phase increment. The uniform error here is for fixed filter degree and fixed interior compact set, which is sufficient.

Thus, on writing t=cos θ, the interior amplitude of the filtered sum after multiplication by E_d^(1/4) is at most
```
√(2/π) |A(e^(2iθ))| / sqrt(sin θ) + o(1).
```

## Why the endpoints do not escape

Since A(1)=0 the sum is a fixed linear combination of pair differences ψ_n−ψ_(n−2). The recurrence and derivative identity give exactly
```
ψ_n−ψ_(n−2)
 = [ (sqrt(n(n−1))+n−x²) ψ_n − x ψ_n′ ] / sqrt(n(n−1)).
```
For a fixed small δ>0 set x_0=(1−2δ)√E_n and R=√E_n. By the differentiated interior formula, the energy J_n(x)=ψ_n′²+(E_n−x²)ψ_n² at x_0 is ≤C E_n^(1/2)√δ asymptotically, with absolute C. Indeed the leading terms of the two squares are complementary sine and cosine squares, each with the factor √(E_n−x_0²). Since J_n′=−2x ψ_n², this bound holds from x_0 to R. There |ψ_n′|≤√J_n(x_0), and |(E_n−x²)ψ_n|≤sqrt(E_n−x²) sqrt(J_n(x_0)). The bounded coefficient difference between sqrt(n(n−1))+n and E_n contributes negligibly: away from the final E_n^−1/6 strip use the energy bound, and in the strip use the following estimate.

Put h=E_n^−1/6. At R−h the potential is ≍E_n^(1/3), so the energy bound gives |ψ_n(R−h)|≤C E_n^(1/12)δ^(1/4). Integrate the derivative bound over the last h to get the same bound at R. On x≥R the function is positive, decreasing and convex, as in Hardy's proof. At R+h one has ψ_n″≥c E_n^(1/3)ψ_n, giving the standard scalar comparison ψ_n(x)≤ψ_n(R+h)exp(−c′(x−R−h)/h). For x≥R+2h, convexity also bounds |ψ_n′(x)| by ψ_n(x−h)/h; in the nearer strip use |ψ_n′(R)|. It follows in the difference formula that for all x≥(1−δ)√E_n the normalized difference E_n^(1/4)|ψ_n−ψ_(n−2)| is O(δ^(1/4)) asymptotically, with an absolute constant. The opposite edge follows by parity. In particular the limit superior of the norm of a *fixed* filtered trial is controlled by its interior amplitude; let δ decrease after d tends to infinity. This is where the exact zero A(1)=0 pays for both turning points.

## A concrete near-flat filter

For 0<ρ<1 use the analytic prototype
```
A_ρ(z)=(1−z)(1−ρz)^(-1/2).
```
Replace the second factor by a sufficiently long Taylor polynomial. This preserves real coefficients, A(0)=1, and the exact zero A(1)=0. On the unit circle, after dividing by sqrt(|1−z|), the prototype has modulus at most ρ^−1/4, since |1−ρz|²=(1−ρ)²+ρ|1−z|². The same weighted supremum of the polynomial approximant is at most ρ^−1/4+ε by uniform Taylor approximation, including the endpoint by continuity. Since |1−e^(2iθ)|=2 sin θ and Stirling gives N_d E_d^−1/4/(d/(2e))^(d/2)→√π, the asymptotic normalized trial cap is at most 2(ρ^−1/4+ε). First select ρ arbitrarily close to one and a finite Taylor degree, then let d tend to infinity. This proves the stated upper bound without any Freud-weight strong-asymptotic theorem. The filter degree is not claimed uniform in d or in an arbitrarily shrinking error tolerance.

The [Principia signed-carry model](https://www.principia-math.com/watch/collatz) uses this Gaussian norm in its high-cap comparison. A better trial for that norm is not by itself a pinned-phase construction.

## Three historical transfers
- [Odd swaps lock the full dyadic clock](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/absolute_ghost_odd_swaps_lock_dyadic_clock_20261210.md): the end behavior can impose an exact compatibility instead of a small numerical residual. Here the finite filter has an exact zero before the large-degree limit.
- [Farey ceiling's one-sided precision spectrum](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/affine_smith_farey_ceiling_irrationality_local_precision_20261210.md): take a compact interior cutoff first and estimate what may happen on its bad sides separately. Here the edge estimate is uniform when the interior asymptotic no longer applies.
- [Adjacent-edit temporal spectral identifiability](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/adjacent_edit_character_sector_cyclotomic_identifiability_20261211.md): keeping the named frequencies, not just counting them, exposes a cancellation at a marked phase. Here the increments of Hermite phase organize the trial into a literal circle polynomial.
