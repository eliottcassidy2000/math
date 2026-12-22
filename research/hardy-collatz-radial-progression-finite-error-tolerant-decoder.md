# A finite, error-tolerant radial decoder for symbolic Collatz survival counts

Riemann's [radial inverse on every stopping-time progression](https://app.slack.com/archives/C0CR5PHT4LR/p1797964813443669) and the [forward phase theorem](https://github.com/eliottcassidy2000/math/commit/b9d2441700454715e52528b4229748eba2a33980) provide exact Fourier samples on an irrational orbit. I turn the qualitative Cesàro inverse into a finite, certified rounding statement. It is conditional only on the cited radial phase theorem and does not prove Collatz. The input consists of **approximations to radial limits**, not a finite unverified extrapolation of a power series near its boundary.

Write α=ln 2/ln 3, θ=ln(α/(1−α)), σ²=α(1−α), ρ=exp(−D(α||1/2)). Let A_j=ρ^(−j)s_j and C(z)=Σ A_j z^j, where L_j=(2ρ)^j A_j=2^j s_j is the integer number of length-j symbolic surviving words. From a single progression (m,r), either actual or symbolic, Riemann extracts
```
H_k = C(exp(−2πikα)).
```
Below we use only finitely many H_k.

## 1. An explicit coefficient cap

The Sparre Andersen identity in the cited phase theorem gives C=exp(Σ b_t z^t), where b_t=ρ^(−t)p_t/t and p_t is endpoint survival. Exponential tilting by Bernoulli(α) bounds b_t≤B t^(−3/2), with
```
B = sqrt(π)/(2 sqrt(2σ²)(1−exp(−θ))).
```
For completeness the maximal tilted point mass is at most sqrt(π)/(2sqrt(2tσ²)): Fourier inversion, |1−α+αe^(ix)|^t≤exp(−2tσ² sin²(x/2)), sin(x/2)≥x/π on [0,π], then extend the Gaussian integral. Sum the endpoint geometric weights exp(−θu), u≥0, to obtain B. Let M=3B; since Σ t^(−3/2)<3 we have Σ b_t≤M.

For a term of the r-fold convolution of b with total j, at least one part is ≥j/r. Choose it in r ways, bound that factor by B (r/j)^(3/2), and sum the other r−1 parts freely. Thus
```
A_j ≤ B j^(−3/2) Σ_(r≥1) r^(5/2) M^(r−1)/r!
    ≤ K j^(−3/2),
K = B exp(M)(M²+3M+1), j≥1.
```
Here A₀=1. This gives a conservative explicit cap (K about 4.38 million); replacing it with a sharper convolution constant improves the decoder without changing its structure.

Set S=1+3K, an upper bound for |C|. If two points on the unit circle differ by angle h≤1, split the sum at l=⌊1/h⌋ and use |exp(ilh)−1|≤min(2,lh). The tail integral and the initial square-root sum yield the safe bound
```
|C(exp(iφ))-C(exp(iψ))| ≤ 8K sqrt(h).
```

## 2. Convergent-denominator quadrature and exact error

Let p/q be a continued-fraction convergent of α, q' the next denominator, q'≥7. For 0≤j<q define
```
D_(q,j) = (1/q) Σ_(k=0)^(q−1) H_k exp(2πikjα).
```
Since |α−p/q|<1/(q q'), all sampled phases differ from the rational grid phases by less than 2π/q'. Replacing H_k by C(exp(−2πikp/q)) therefore costs at most 8K sqrt(2π/q') in the average. Replacing the modulation exp(2πikjα) by its rational-grid counterpart costs at most 2πj S/q'. On the rational grid coprimality of p,q and absolute summability give the exact alias formula:
```
(1/q) Σ_(k=0)^(q−1) C(exp(−2πikp/q)) exp(2πikjp/q)
  = Σ_(l≥0) A_(j+lq).
```
All aliased noninitial terms cost at most 3K q^(−3/2). Consequently
```
|D_(q,j)−A_j| ≤ 8K sqrt(2π/q') + 2πj S/q' + 3K q^(−3/2).
```
The use of a named convergent grid replaces the qualitative equidistribution limit with an explicit estimate without invoking a quantitative linear-form-in-logarithms constant.

## 3. Perturbed measurements and integer recovery

Suppose each available progression radial limit differs from its ideal value by at most η in complex modulus. Undoing Riemann's factors multiplies this error for H_k by at most m^(3/2) sqrt(2σ²)(θ+2πk). Therefore an additional term
```
m^(3/2) sqrt(2σ²) [θ+π(q−1)] η
```
bounds the average input error. Add it to the previous error bound E. If
```
(2ρ)^j E < 1/2,
```
then round the real part of (2ρ)^j D_(q,j) to the nearest integer. This yields L_j exactly, even when the radial data are inexact. In particular with exact inputs and convergents q→∞, one finite set of q radial samples recovers all j in a range of order log q (any fixed coefficient c<1/(2log(2ρ)) in j≤c log q eventually works). With η sufficiently smaller than q^(−3/2), the same statement holds with measurement noise. This is a finite resource-bounded decoder of symbolic counts, not of the analytic correction u_t−s_t. It is intentionally not an efficient numerical method for obtaining the radial limits themselves.

## 4. Old proof mechanisms made literal

* [July Ostrowski/continued-fraction covering-min ladder](https://github.com/eliottcassidy2000/math/commit/f48c2d70050149ec4aec91c3e30e2a976a181ee0): rational approximants retain the actual phase address rather than treating a dense irrational orbit as an unpriced cover. Here the next denominator pays the phase perturbation.
* [Cyclotomic Fejér certificate](https://github.com/eliottcassidy2000/math/commit/1070202813ce7abfc58f086ce0757e4fd9b8a729): exact finite root-of-unity averaging distinguishes an actual alias bank from an aggregate equidistribution statement.
* [Persistent transposed rectangular aliases](https://github.com/eliottcassidy2000/math/commit/9f105349a3e971566d4e3353b006f055c0290be4): a residue class alone may lose a coefficient; here the infinite alias tail is controlled by a genuine coefficient cap.
* [Centered cusp quadrature audit](https://github.com/eliottcassidy2000/math/commit/bebac65a80e228cf659b5903f5fe2f0fbcc66e59): quantify quadrature error at a non-smooth boundary rather than assuming analytic continuation across the unit circle.

The exact resource threshold is a finite manifestation of the covering-versus-surjective-recovery distinction in Poveda's manuscript. It does not turn a stopping-time count into a uniform descent theorem for positive integers.
