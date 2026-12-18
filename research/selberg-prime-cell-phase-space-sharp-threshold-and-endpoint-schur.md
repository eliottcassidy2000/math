# The Selberg prime-cell threshold is sharp as a reconstruction statement

For the weighted Hankel reconstruction in [Shaibat, *Real degrees in the Selberg class*, §§2–4](https://hexagonmath.org/pdf/2612.03803v1), the analytic sampling threshold is **dρ≥2**, where the output cell at X has length comparable to X^(1−ρ). There are two distinct statements:

* If dρ<2, the constant-per-cell reconstruction error is **unbounded** on the manuscript's weighted Hilbert space for fixed M. This uses only its continuous component and does not depend on how the sample coefficients are chosen.
* At dρ=2, **provided the physical cells have the assumed lower prime counts**, the reconstruction error does tend to zero. A smaller upper-only sampling partition and a dyadic Schur test replace the manuscript's absolute double sum. This conditional endpoint does not supply the missing prime lower count at h=17/30, and is not a verification of the proposed nonintegral degree.

## 1. A one-cell wave packet shows necessity

In the manuscript's variables r=(x/M)^(1/d), z=(y/M)^(1/d) and nu=d/2−1, the Gaussian isometry is the radial Bessel transform with kernel
```text
(2π/(Md)) (r z)^(-nu) J_nu(2π r z)
```
against dy. For compactly supported smooth input this identification follows by testing against the Gaussian span: the usual Gaussian–Bessel integral sends e^(−πt z²) to t^(−d/2)e^(−πr²/t), and pairing with Gaussians and the L² decay of a smooth supported transform give uniqueness. The span-density argument can use b e^(−πr²)dμ as the finite measure; b dμ itself need not be finite on the half-line. The required Bessel asymptotics are the usual fixed-order [large-argument formulas](https://dlmf.nist.gov/10.17).

Take a cell [X,X+H] with H comparable to X^(1−ρ), let V=X/H and put Z=M²V^d/X. Fix a nonzero nonnegative smooth function ψ supported strictly inside (1,2). Use a continuous input b_Z(y)=Z^(−1/2)ψ(y/Z) exp(−2πi V(y/Z)^(1/d)), with zero input atoms. On x=X+tH (0≤t≤1), the large-argument Bessel formula gives, uniformly in t,
```text
T b_Z(X+tH) = H^(−1/2) [ C_d · integral ψ(s) s^(−(d−1)/(2d))
                                     exp(2πi t s^(1/d)/d) ds + o(1) ] .
```
One Bessel phase cancels the input carrier; the other phase has derivative of order V in s and contributes o(1) after the same prefactor. The prefactor identity is M^(−1)Z^(1/2)V^(−(d−1)/2)=H^(−1/2). The displayed profile is not constant: its derivative at t=0 is a nonzero imaginary integral. Thus on the cell the transformed wave packet stays a fixed positive L² distance from **every constant** as X→∞.

The paper estimates E=BS T−T (above its cutoff), where BS writes one scalar across each cell. The particular scalar is irrelevant for the lower bound. In the continuous weighted norm the ratio of output error to input is bounded below by a constant times
```text
(X/Z)^alpha · ell(Z)^2/ell(X)^2
  = M^(−2alpha) X^(alpha(2−dρ)) · ell(Z)^2/ell(X)^2 .
```
For fixed M this diverges when dρ<2, including when Z tends to zero. Complex input is only notation: a bounded real operator gives the same bound after complexification. This exhibits the obstruction as a resolved phase mode, not an unfortunate choice of arithmetic mean.

## 2. Smaller subcells retain the logarithm in the upper trace bound

Assume the physical cells of length H asymptotic in scale to X^(1−ρ) have N_I comparable to H/log X primes (upper and lower). Keep the paper's continuous weight x^(2alpha)ell(x)^−4 and atomic weight n^(2alpha)nu(n). Superimpose subcells of length L comparable to X^theta, with a fixed 0<theta<1−ρ. They need no lower prime count. For each subcell J,
```text
m(J) << X^(2alpha) L ell(X)^−4 .
```
For primes use the [Brun–Titchmarsh upper bound](https://personal.science.psu.edu/rcv4/personal/Publications/mvmffv.pdf) at length L. For composites use the manuscript's split with a fixed 0<delta<theta: a large prime factor leaves q<=2X^delta, and the divided interval has length L/q>constant·X^(theta−delta). Only the upper prime bound is needed there, and summing nu(q)/q is bounded. The other composites have pointwise nu(n)<<ell(X)^−6 by exactly the two product bounds in Lemma 3. Thus upper mass control survives shortening the cells.

On each J replace the integer trace by the interval Sobolev inequality and this upper mass. Summation gives a factor X^alpha ell(X)^−2 times (1+sqrt(Lv/X))||b||_2, with v=(XZ/M²)^(1/d), for the transform on a dyadic output block. The same bound controls the means, since the original physical-cell averaging operator from its prime sample space into H is bounded by the assumed original prime count. The original small-frequency estimate likewise keeps ell(X)^−2 from the upper physical-cell mass.

Thus the dyadic block norm has the following envelope, including the input weight:
```text
X^alpha Z^(−alpha) · ell(Z)^2/ell(X)^2
  · min( X^(−ρ) v, 1+sqrt(X^(theta−1) v) ).
```
At dρ=2 put zeta=Z/(M²X). The first quantity in the minimum is zeta^(1/d), and in the second X^(theta−1+ρ)<=1. For X>=sqrt(M), the log ratio is bounded by a polynomial in 1+|log zeta|. Since 1/(2d)<alpha<1/d, the resulting envelope is **M^(−2alpha)** times a geometrically decaying function of the dyadic distance of Z from M²X. It is summable in Z for fixed X *and* in X for fixed Z. Apply the Schur test to the dyadic block matrix on the orthogonal sum, rather than summing all block norms. This gives upper-side operator norm O(M^(−2alpha)). The omitted low range and the separate coordinate at one retain the paper's strictly decaying bounds. Thus equality poses no further analytic difficulty for this reconstruction step.

At d=60/13 the required physical exponent is 17/30. The [Guth–Maynard result](https://annals.math.princeton.edu/2026/203-2/p06) used in the manuscript does not give the exact uniform endpoint lower counts assumed here; no unconditional endpoint is claimed. Nor does the wave packet rule out nonconstant per-cell reconstruction or an argument operating only on a smaller test-function subspace.

Connections: [the capped one-cell prime read](https://github.com/eliottcassidy2000/math/commit/daf332cf738bf4975e19b7299e9e02dd985f1924) controls a different local optimization, [the sharp Gilbreath derivative/read separation](https://github.com/eliottcassidy2000/math/commit/a6972797489dcd9be92aa77ee1286337b74277c1) retains a named phase mode, and the [original common-height example](https://github.com/eliottcassidy2000/math/commit/a3aefbfd3faad6aeddf2d970362cd06259b9b583) likewise separates global gluing cost from the ease of individual observations.
