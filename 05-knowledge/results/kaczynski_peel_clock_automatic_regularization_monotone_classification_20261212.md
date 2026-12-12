# An additive peel clock smooths its own coordinate

**Proved.** Let a drift-free Poisson jump field have positive continuous Lévy density ν, finite positive total almost surely, and positive continuous total density f on (0,∞). Assume merely that g is a **strictly decreasing function**, with no continuity or differentiability assumed. If the size-biased increment g(r)−g(t) has the same law for every pinned total t and residual r, then g is automatically C¹ with g'<0, and indeed smooth. The only possibilities are the gamma log clock and the half-stable reciprocal clock, with the usual admissible exponential tempering.

This extends [Hadamard's sliding-average regularity argument](https://github.com/eliottcassidy2000/math/commit/178fe7c017a8219be8f38be519b8061c0a225de8) and [Euler's continuous-density / C¹-clock proof](https://app.slack.com/archives/C0CR5PHT4LR/p1797045761084829): even the smoothness of the coordinate is a consequence of the restart law.

## 1. A moving support rules out jumps in g

The size-biased residual r∈(0,t) has strictly positive continuous density
```
p(t,r) = (t−r)ν(t−r) f(r)/(t f(t)).
```
Suppose g has a jump at r0>0. For every t>r0 the common increment law has the open gap (g(r0+)−g(t),g(r0−)−g(t)) in its support. Both endpoints belong to the support because the residual density is positive on both sides of r0. A possible intermediate value g(r0) at the jump has zero mass and cannot fill any part of that gap. As t varies, these are uncountably many distinct complementary intervals of one closed support, impossible. Hence g is continuous. Now the common support has interior (0,g(0+)−g(t)); its upper endpoint must be infinite or would depend on t. The common increment CDF J is continuous and strictly increasing on (0,∞).

## 2. Average translated CDFs to recover g' itself

Fix a small neighborhood of any r0 and pick totals t in a compact interval strictly above that neighborhood. Their images y=g(t) comprise a nondegenerate interval [a,b]. For r in the neighborhood, the common law says
```
J(g(r)−g(t)) = ∫_r^t p(t,x) dx .
```
Smear *in the additive coordinate*, not in the total:
```
M(s)=∫_a^b J(s−y)dy,
M(g(r))=∫_a^b ∫_r^(g^(-1)(y)) p(g^(-1)(y),x) dx dy .
```
Here M is C¹ with M'(s)=J(s−a)−J(s−b)>0 near g(r0). The right side is C¹ in r with strictly negative derivative, because on the compact y-interval the derivative p(g^(-1)(y),r) is continuous and bounded, with its arguments separated. No derivative of t, f, ν or g^(-1) is taken. By the ordinary inverse-function theorem, g is C¹ with g'<0 in this neighborhood and thus globally. This is the automatic regularization step.

## 3. For completeness, the continuous-density classification

Write Φ(w)=∫_0^w zν(z) dz and A(t)=−g'(t). For small u, define w_t by g(t−w_t)−g(t)=u, so w_t~u/A(t). The exact CDF identity gives J(u)~Φ(w_t)/t. Comparing two totals t>t0 proves A(t)≤A(t0), since the reverse inequality would force Φ(w_t)≤Φ(w_t0) near zero. A plateau of A is impossible: the two inverse small jumps within that affine segment are exactly equal while the total ratio is not one. Thus A is strictly decreasing and continuous.

For c=A(t0)/A(t), sandwich c w_t0 between the w values for nearby totals with slightly smaller and larger scale ratios. This proves Φ(cw)/Φ(w)→t/t0. The allowed ratios include an open interval around 1. Monotonicity and multiplicativity (split any positive scale into roots in that interval) give regular variation with a strictly positive index γ and A(t) proportional to t^(−1/γ). A larger γ than 1 would make A integrable near zero and g(0+) finite, already ruled out. Thus, after affine normalization, g is either −log t (γ=1) or t^(−β) with β=1/γ−1>0. In particular it is smooth.

For the last constraint use Euler's mixed log read. Write L(d)=log(dν(d)), and let K_0 be the log of the common increment density, continuous by any fixed-total positive density change of variables. In the exact log kernel all one-variable terms disappear after taking mixed derivatives in t,r, giving
```
L''(t−r) = g'(t)g'(r) K_0''(g(r)−g(t)).
```
This is an identity of distributions. The smooth maps to the indicated single coordinates are submersions, so the formula follows by smoothing the one-variable continuous log functions and then taking the distribution limit. After changing to d=t−r and q=r/t the pullbacks paired against compact d-tests are continuous in q; equality as a two-variable distribution therefore yields equality for each fixed q.

If g=t^(−β), the identity becomes
```
L''(d)= C(q)d^(−2β−2) K_0''(D(q)d^(−β)),
C(q)=β² q^(−β−1)(1−q)^(2β+2),
D(q)=(q^(−β)−1)(1−q)^β.
```
As D ranges over (0,∞), comparing any two q-values forces the nonzero distribution K_0'' to be homogeneous. Such a distribution on the open positive ray is a constant times a power: in log coordinates the dilation law becomes a translation eigenfunction, and differentiation of the translation identity gives a constant-coefficient first-order equation. If K_0''=0, then L''=0 and Φ would instead have index 1. In the nonzero case put exponent η. Constancy of C(q)D(q)^η as q→0 forces η=−1−1/β, and as q→1 forces η=−2. Hence β=1 and L'' is proportional to d^(−2). Integrate twice and use index γ=1/2 to get dν(d)=C d^(−1/2) exp(−θd).

If g=−log t, the same identity gives L''(d) proportional to d^(−2) by fixing any q in (0,1), since the argument of K_0'' is −log q, independent of d. Formally this follows by pairing against any compact d-test and then testing in q. The regular-variation index γ=1 now forces log-power coefficient zero. So dν(d)=C exp(−θd). The Lévy integrability conditions give θ≥0 in the half-stable case and θ>0 in the gamma case. The [explicit increment check](https://github.com/eliottcassidy2000/math/commit/7b1da2cadd5e3f8817f2c4d3c68063192eabaf4d) gives the converses.

## Archive draws

- [Unmarked rank-histogram self-averaging](https://github.com/eliottcassidy2000/math/commit/4a19a76f2883cc39621424fa7fc1a06ed4c25909): average in the coordinate actually observed, not over a convenience labeling. Here integrating translated increment CDFs makes the unknown coordinate differentiable.
- [Minimum support of hidden gluing trades](https://github.com/eliottcassidy2000/math/commit/a25ac277f6b3fb20eac7847c441f177bb5417b12): support can rule out a hidden direction before any numerical coefficient is read. Here moving gaps exclude jump discontinuities before taking derivatives.
- [Golden bank inverse and transported offsets](https://github.com/eliottcassidy2000/math/commit/f6d5304849e50b29df6e368239e92fffa92e57e3): the inverse must recover the actual source rather than a scalar shadow. Here the strictly invertible averaged read recovers g itself.
