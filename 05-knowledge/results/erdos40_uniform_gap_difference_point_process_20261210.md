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

## A cap-independent correction of 10^(-5) by a weighted radial test

Combine the holomorphic obstruction of Kaczynski, Euler's common trimmed arc, and the radial polynomial test also obtained independently by Kaczynski (https://github.com/eliottcassidy2000/math/commit/e28cc1c6464d9e776ffbc735ef2ac51133483612). Keeping the exact weight of the area variance and the next positive radial moment gives

    (π/4)c(A)^2 ≤ R₀−1−10^(-5).

Fix one set and cap, set L=R₀−1, and suppose 0≤η=L−πc(A)^2/4≤10^(-5). Normalize μ_X by (XL)^(-1/2) and take a vague subsequence μ. Write B(u)=∫exp(−2ux)dμ, b(u)=(2u)^(-1/2), and G_X(z,θ)=(XL)^(-1/4)∑exp(−az/X+2πiaθ), with θ uniform.

The cap, central Cauchy–Schwarz and lower counting envelope give 1−η/L≤2uB(u)^2≤1. For z on the disk D_R of radius R=47/50 centered at 1, excise the common arc |θ|≤(M+1)/X; imaginary shifts by Im(z)/(2πX) leave the central arc |θ|≤M/X in the excision. The expanded mean square on the remaining arc for |G_X(z)|²−b(u), u=Re z, has double upper limit (X→∞, then M→∞) at most

    L B(u)^2(1−2u B(u)^2)+(B(u)−b(u))² ≤ (η+η²)b(u)^2.

Indeed the full fourth-moment cap in this normalization is (L+1)B(u)^2, the excised fourth moment costs at least 2u L B(u)^4 in the double limit, the unexcised second moment tends to B(u), and the measure tends to 1. To integrate these statements use the uniform growth bound and fixed L: full fourth moments are bounded uniformly in u in the compact interval [1−R,1+R] by the representation cap, so dominated upper limits apply. Integration in polar coordinates gives the **exact area weight**
`∫_(D_R)b(Re z)² darea = π(1−sqrt(1−R²)) < 2π/3 < 2.1`,
using the angular integral of (1+r cos θ)^(-1). Thus, for a suitable fixed M and large X, some θ in the remaining arc gives a holomorphic g=G_X(·,θ) with

    E = ∫_(D_R) (|g|²−b)^2 darea < 1/40000 = 0.000025.

Here the double upper expected error is at most 2.1(10^(-5)+10^(-10)), strictly below the displayed target, and the remaining arc has measure tending to one.

**Coarse guard.** Cauchy–Schwarz gives ∫_(D_R)|g|² < sqrt(2.8·2.1)+sqrt(2.8/40000)<5/2. For each point in the radius-71/100 disk use its centered disk of radius 23/100, contained in D_R. Orthogonality of monomials in disk area gives
`|g'|≤sqrt(5/π)/(23/100)^2<24`.
If |g|²≤1/16 at a point of the radius-r disk, r=7/10, then on its centered radius-1/100 disk |g|≤1/4+24/100=49/100, while b>54/100. The deviation is >29/100, which costs π(1/100)^2(29/100)^2>1/40000, impossible. Thus h=log|g|² is harmonic on the radius-r disk. On that disk `|h−log b|≤5 ||g|²−b|`: for x≥1/16 and b≥.54 the largest secant slope below b is at x=1/16, b=.54, and is <5; above b the derivative is at most 1/.54.

**Radial test.** Let ψ(z)=|z−1|²−r²/2 on the disk of radius r. It integrates to zero against every harmonic function there. For s the squared circular radius, the circular mean of log b is a constant plus s/8+3s²/64+ higher powers with nonnegative coefficients from the log series. Each positive power has positive integral against ψ, since the area distribution of s is uniform on [0,r²]. In particular
```
∫ ψ log b ≥ (1/8+3r²/64) ||ψ||₂²,
||ψ||₂² = π r⁶/12.
```
The second term uses Cov(s,s²)=r² Var(s). Then Cauchy–Schwarz and the logarithm comparison give
```
E ≥ (1/8+3r²/64)^2 π r⁶ / 300 > 1/40000   (r=7/10),
```
contradiction. The coefficient is cap independent, though choosing how far out to go need not be effective. This remains a positive upper bound on c, not the conjectured zero liminf.
