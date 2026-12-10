# A uniform strict gap below the Erdős #40 Abel ceiling

2026-12-10. In the ordered convention let r_A(n)=#{(a,b)∈A²:a+b=n}, and suppose r_A(n)≤R. Put R₀=2 floor(R/2)≥2 and c(A)=liminf A(X)/sqrt X. Then **for each fixed R₀ there exists δ_R₀>0 such that**

    c(A) ≤ 2 sqrt((R₀−1)/π) − δ_R₀.

The difference-fiber proof below is compactness. The final section provides a separate explicit absolute correction to the squared ceiling. It does not show c(A)=0, let alone settle the general scale question in #40. It strengthens the seminar's central/high-frequency bound by ruling out even a sequence of candidates approaching it. Background: https://matematicas.uam.es/~franciscojavier.cilleruelo/Papers/infinit2%20B2%5Bg%5D%20sequences.pdf. The specific starting point is Euler's fourth-moment split (Slack 1796924190.228919) and Parmenides's saturation analysis (1796924256.159339).

## A sequence that would saturate

Suppose no uniform gap exists. Choose sets A_j with c(A_j)→c_*:=2 sqrt((R₀−1)/π), and scales X_j→∞ so large that A_j(t X_j)/sqrt(X_j)≥(c_*−o(1))sqrt(t) uniformly for t≥1/j. (The definition of liminf permits this, by choosing X_j/j beyond the threshold for each j.) The cap gives a uniform A_j(T)=O_R(sqrt(T+1)) by counting all pairs with both entries at most T. Extract a vague limit μ of X_j^(-1/2) ∑δ_(a/X_j). The growth bound gives convergence under exponentially decaying weights and μ([0,t])≥c_*sqrt(t) at continuity points. A bound only for sufficiently large sums can be made global by discarding an initial finite part of each set; c(A_j) is unchanged.

For s>0 write
```
F_(j,s)(θ) = ∑_(a∈A_j) exp(−s a/X_j) exp(2πiaθ),
ν_s = exp(−s x) μ,
b_s = ∫exp(−2s x) dμ,  β_s=b_s².
```
The cap yields limsup ∫|F|⁴/X_j ≤R₀β_s. Indeed the even off-diagonal coefficients f(n) satisfy f²≤R₀f, and adding the diagonal contributes O_R,s(sqrt X_j) by the growth bound. Parseval gives ∫|F|²/sqrt X_j→b_s. For each fixed M, the central arc |θ|≤M/X_j uses only O_s(M) of this second moment, so the outer fourth moment divided by X_j is at least β_s in liminf. On the central arc F_(j,s)(u/X_j)/sqrt X_j→ν̂_s(u) uniformly on compact u (exponentially weighted first moments are uniformly bounded). The limit central fourth moment as M→∞ is ||ν_s*ν_s||₂², infinite if necessary. Pairing this convolution with exp(−s t) on t≥0 yields at least 2sβ_s² by Cauchy–Schwarz. Therefore 1+2sβ_s≤R₀. At s=1 our lower bound for μ forces β_1≥π c_*²/8=(R₀−1)/2, so everything is equal. Since exp(−2x) reads the integrated nonnegative gap of the CDF from c_*sqrt(x), equality already forces μ([0,t])=c_*sqrt(t) and density ρ(x)=c_*/(2sqrt x) for x>0. All s>0 now saturate: β_s=(R₀−1)/(2s).

## Difference Fourier coefficients at all temperatures

Set G_s(u)=|ν̂_s(u)|² and K_s(y)=∫_(x≥0) exp(−s(2x+y))ρ(x)ρ(x+y) dx for y>0. G_s belongs to L² by the fourth-moment bound; its inverse Fourier transform is the autocorrelation density, with the stated continuous representative on [1,2]. Let
```
D_(j,s)(h) = ∑_(a,a+h∈A_j) exp(−s(2a+h)/X_j), h≥1.
```
It is a nonzero-index Fourier coefficient of |F_(j,s)|². Saturation implies
```
lim_(M→∞) limsup_(j→∞) (1/X_j) *
 || |F_(j,s)|² − b_s sqrt(X_j)
    − X_j G_s(X_j θ) 1_(|θ|≤M/X_j) ||_(L²(T))² = 0.
```
For the central arc this follows from compact uniform convergence and the negligible constant. On the complement, expand the square: the outer second moment normalized by sqrt(X_j) tends to b_s for fixed M; the outer fourth moment normalized by X_j has limsup at most R₀β_s−∫_(−M)^M G_s², tending to β_s, exactly the contribution of the flat term. This justifies the double limit.

By Parseval, the constant is absent for h≠0. The truncated low term has coefficient ∫_(−M)^M G_s(u) exp(−2πi (h/X_j)u) du. For each fixed M, its squared distance from K_s sampled at h/X_j in [1,2] tends by Riemann sums to its squared L² distance on that interval; both functions are continuous there. This distance tends to zero as M→∞ by Plancherel on R. We conclude for every s>0 that
```
(1/X_j) ∑_(X_j≤h≤2X_j) |D_(j,s)(h)−K_s(h/X_j)|² → 0.
```

## The indivisible mass contradiction

By the last equation, for any fixed finite list of positive integers s, almost all h in [X_j,2X_j] satisfy all the displayed approximations to any fixed tolerance. Diagonalize to select h_j that satisfy them for every positive integer s in the limit, and take a subsequence with t_j=h_j/X_j→t∈[1,2]. Construct finite positive measures on [0,1]:
```
λ_j = ∑_(a,a+h_j∈A_j) exp(−2a/X_j) δ_(exp(−2a/X_j)).
```
Their k-th moments, k≥0, are exp((k+1)t_j) D_(j,k+1)(h_j). All converge to the moments of the pushforward of exp(−2x)ρ(x)ρ(x+t) dx under z=exp(−2x). The zeroth moments are bounded and polynomial approximation gives weak convergence to that measure. It is nonatomic and has positive mass in every nonempty open interval in (0,1).

But the weight of an individual atom of λ_j at z is an integer multiple of z. Take a closed interior interval [u,v]⊂(0,1) so small that the limit mass there lies strictly between zero and u. Its boundary has zero limiting mass; the observed masses in that interval converge to the limiting mass. Each is either zero or at least u, an impossibility. This proves the uniform gap.

The key distinction is between separate scalar moment equations and all weights on the **same** difference fiber. A nonatomic solution to the continuum equalities cannot be lifted to those integer atoms. The compactness proof can be converted into a finite list of temperature tests and tolerances for each R₀, but no explicit constants are asserted here.

## Explicit absolute correction by a finite analytic test

Quantifying [Kaczynski's holomorphic obstruction](https://github.com/eliottcassidy2000/math/commit/9419f4410f7c7145158273c766061d053848e473) gives the following cap-independent number:

    (π/4)c(A)^2 ≤ R₀−1−2^(−100).

The constant is deliberately conservative. Fix one candidate A and cap, put L=R₀−1, and suppose η=L−πc(A)^2/4 is between zero and 2^(−100). Along any vaguely convergent sequence of normalized measures μ_X=(XL)^(-1/2)∑δ_(a/X), let B(u)=∫e^(−2ux)dμ. Define the random holomorphic function of z (θ uniform on the circle)

    G_X(z,θ) = (XL)^(-1/4)∑_(a∈A) exp(−az/X+2πiaθ),
    b(u)=(2u)^(-1/2).

All cutoffs below may be chosen for this fixed cap before sending X to infinity; all numerical bounds in the resulting test are independent of the cap. Pair counting gives A(t)≤3sqrt(Lt) for t≥1 (R≤L+2≤3L, 2 floor(t)+1≤3t), and no positive integers for t<1. The normalized counting measure therefore has CDF at most 3sqrt(t). By integrating against the exponential, for u≥1/4 we have E|G_X(u+iv)|²≤3sqrt(π)/(2sqrt(2u))<4. The lower liminf envelope and the central/outer split give

    1−η/L ≤ 2u B(u)^2 ≤ 1.

Here the central fourth-moment bill in the new normalization is at least 2u L B(u)^4 and the total bill is at most (L+1)B(u)^2. On the complement of the arc of radius M/X, the mean squared modulus tends to B(u) for fixed M. Expanding the squared deviation about B(u), then taking X→∞ and M→∞, bounds the outer mean squared deviation of |G_X(u)|² by L B(u)^2(1−2u B(u)^2)≤η B(u)^2. The removed probability vanishes, and imaginary shifts preserve the distribution. On 3/4≤u≤5/4 we have |B(u)−b(u)|≤η and B(u)^2≤1. Thus with τ=2^(−12), at each fixed z on that strip

    limsup Pr( | |G_X(z)|² − b(Re z) | > τ/2 ) ≤ 16 η / τ².

This statement follows by Chebyshev on the outer arc with threshold τ/4 and then letting M→∞; it does not bound the fourth moment on the central arc.

On the disk D of radius 1/2 about 1, the sub-mean inequality for |G|² over radius-1/4 disks gives

    E sup_D |G_X|² ≤ (16/π) ∫_(|z−1|≤3/4) E|G_X(z)|² darea ≤ 36.

Hence sup_D |G_X|≤16 with probability at least 1−36/256. Call this the bounded event. There the derivative is at most 64 on the disk of radius 1/4 about 1 by the Cauchy estimate. On that smaller disk the Lipschitz constant of |G_X|²−b(Re z) is less than 4096: use 2·16·64 for the first term and less than 1 for the second.

Cover this smaller disk by squares of side 2^(−26), and select one point of intersection in every square that meets it. A partition of the enclosing side-1/2 square gives fewer than 2^52 sample points, including boundary conventions. Each disk point is at distance at most sqrt(2)·2^(−26) from one sample. By the union bound the limiting probability that at least one sample misses the τ/2 tolerance is at most 2^52·16η/τ²≤2^(−20). This and the bounded event have positive intersection for arbitrarily large X. On that intersection the Lipschitz estimate makes the tolerance τ valid **everywhere** on the closed smaller disk, since 4096·sqrt(2)·2^(−26)<τ/2.

In particular G_X is zero-free there and log|G_X|² is harmonic. On the disk its distance from f(Re z)=−(1/2)log(2 Re z) is at most 2τ (use b≥sqrt(2/5) and the mean-value theorem for log). However f''(u)≥8/25 on [3/4,5/4]. On the radius-1/4 circle centered at 1, the coordinate increment has mean zero and second moment 1/32, so the circle average of f exceeds f(1) by at least (4/25)/32=1/200. Harmonic mean value and the uniform 2τ approximation would make this gap at most 4τ<1/200. This is a contradiction. No effective control of how far out the counting liminf begins was needed for the numerical constant.
