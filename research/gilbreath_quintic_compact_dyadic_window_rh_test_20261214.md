# A compact-window sign test for RH of the Bring curve

The [one-log test](https://github.com/eliottcassidy2000/math/commit/ae2e93715e885aecb75a16d2faa5ddb5da31680a) still uses the entire prime prefix. A second difference in log scale localizes it to a fixed multiplicative window. It can also use [the unmarked base-field wheel](https://github.com/eliottcassidy2000/math/commit/7ef6a7d8e519f77fb53973f1680b2666925c61a0), without decoding individual traces.

**Theorem.** Put δ=1/4096, b=1−δ, H=64 log 2, and let h(u)=(u)_+−2(u−H)_++(u−2H)_+. For p>5 let W_p count the values missed by x⁴(x+1) on F_p. Then RH for the [Bring elliptic quotient 50.a3](https://www.lmfdb.org/EllipticCurve/Q/50/a/3), in arithmetic normalization, is equivalent to eventual nonnegativity of
```
V(X) = Σ_(p>5) (30 W_p−11p) p^(−b) log(p) h(log(X/p)).
```
Only primes in [X/2^128,X] can contribute. It is enough to test the knots p, 2^64 p and 2^128 p. RH would give eventual strict positivity; the sign is not established here.

## Forward direction

Write a_p for the signed trace and d_p=(30 W_p−11p)−a_p. The inherited unmarked test proves by fixed-field Chebotarev that Σ_(p≤t)d_p log p=o(t), and d_p is bounded. Partial summation on [X exp(−2H),X] then gives o(X^δ) for its contribution: H is fixed, the weight t^(−b)h(log(X/t)) is piecewise continuously differentiable and supported in that fixed relative interval. This drops the branch decoder.

For the trace component use the same explicit formula as for the one-log test, or subtract twice at ratio e^H. The Mellin multiplier is
```
K(u) = (1−exp(−H u))²/u² .
```
The analytic weight is compact in log scale; at u=0 it has a removable singularity. The trace sum, after division by X^δ K(δ), is
```
1/2 − Σ_ρ X^(i Im ρ) K(ρ−b)/K(δ) + o(1)
```
under RH. The 1/2 is the same removed prime-square term: its unweighted summatory asymptotic is −t/2 by Sato–Tate; after subtracting it, the weight contributes +X^δ K(δ)/2. Higher prime powers and the shifted contour are o(X^δ), as in the one-log formula with this fixed b. The three rescaled lower-order remainders stay o(X^δ).

For 50.a3 the [original smoothing bound](https://github.com/eliottcassidy2000/math/commit/8e481bceef87bed88bcc03fe77a60fdb0e845197) gives |Im ρ|>1/4 and Σ(1+(Im ρ)²)^(-1)<11 under RH. Consequently Σ(δ²+(Im ρ)²)^(-1) ≤187. Use |1−exp(−H(δ+iγ))|≤2 and 1−exp(−Hδ)≥Hδ/(1+Hδ). The entire normalized zero sum has absolute size at most
```
748 δ²/(1−exp(−Hδ))²
≤ 748 (1+Hδ)²/H²
< 748 (65/64)² /(128/3)²
< 1/2,
```
where 2/3<log 2<1. Thus the sign is eventually positive under RH without using any prime below the window.

## Converse and exact knots

For large real u the Mellin transform is K(u)[D(b+u)+D_d(b+u)], with D the first-prime trace series and D_d the bounded branch series. The latter is absolutely convergent in Re(b+u)>1. In Re u>δ no zero of K can cancel a pole, since exp(−H u)=1 only on the imaginary axis. If there is an off-line zero to the right of 1, the transform therefore has a pole to the right of δ. If V is eventually nonnegative, Landau's real-singularity argument places a singularity on the real convergence boundary, also to the right of δ. There its only candidate is a real zero of the elliptic L-function, with residue <0 because K is strictly positive on the positive real axis and the pole of −L′/L has negative residue. The nonnegative tail integral cannot tend to −∞ there. The functional equation removes the reflected alternative to the left. This is the same converse mechanism as before; compact localization preserves every pole to its right.

For real X, V is continuous and affine in log X between the stated knots (the window's two endpoints and middle kink). If all sufficiently large knot values are nonnegative, the same holds everywhere by interpolation. The criterion is an equivalent, not an RH result or a claim about consecutive primes.
