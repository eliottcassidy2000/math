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

## Explicit absolute correction by a radial area test

Combining [Kaczynski's holomorphic obstruction](https://github.com/eliottcassidy2000/math/commit/9419f4410f7c7145158273c766061d053848e473) with Euler's common trimmed arc and an averaged harmonic test gives

    (π/4)c(A)^2 ≤ R₀−1−2^(−25).

Fix one set and cap, and write L=R₀−1 and η=L−πc(A)^2/4. Assume 0≤η≤2^(−25). Along a vague subsequence use the measure μ normalized by (XL)^(-1/2), B(u)=∫exp(−2ux)dμ, and

    G_X(z,θ) = (XL)^(-1/4)∑_(a∈A) exp(−az/X+2πiaθ),
    b(u)=(2u)^(-1/2).

On 1/2≤u≤3/2 the same cap, central Cauchy–Schwarz, and counting envelope give 1−η/L≤2u B(u)^2≤1, hence B≤1 and |B−b|≤η. On the circle excise the arc |θ|≤(M+1)/X before testing z in the disk |z−1|<1/2. After the imaginary shift v/(2πX), the removed set still contains the central arc |θ|≤M/X; it costs o(1) of the normalized second moment at each fixed M. Expanding the squared deviation from b(u) on the remaining region gives, first X→∞, then M→∞, a pointwise upper bound

    L B(u)^2(1−2uB(u)^2)+(B(u)−b(u))^2 ≤ η+η².

In detail the full fourth-moment upper bound is (L+1)B(u)^2, and the removed fourth moment has lower limit at least L times the truncated fourth moment of the tangent Fourier transform on [−M,M], tending to 2uLB(u)^4 or more. The other terms in the squared-deviation expansion use the full second moment and the remaining length tending to 1. The full fourth moments are bounded uniformly in u∈[1/2,3/2] for this fixed L by the representation cap and the uniform counting growth bound, so the same bounds integrate on the disk by dominated upper limits. Thus the trimmed expectation of the disk area error E below is at most (π/4)(η+η²) in the double upper limit. For a suitable fixed large M and arbitrarily large X, the trimmed set has probability close to 1 and some θ gives a holomorphic g=G_X(·,θ) with

    E = ∫_(|z−1|<1/2) (|g(z)|²−b(Re z))² darea < 2^(−30).

We now rule out any such g using two direct estimates.

1. Cauchy–Schwarz gives ∫|g|² ≤ π/4+sqrt((π/4)E)<1. At every point within radius 17/64, use its own radius-15/64 disk. Orthogonality of the Taylor monomials in disk area gives |g|²≤1/(π(15/64)^2)<9 and |g'|²≤2/(π(15/64)^4)<225. Thus |g|²−b(Re z) has Lipschitz constant <91 there. If |g|²≤1/4 at a point within radius 1/4, its deviation from b is initially at least sqrt(2/5)−1/4, and stays >1/5 on the centered radius-2^(−9) disk. That disk alone costs more than π·2^(−18)/25>2^(−25), impossible. Therefore h=log|g|² is harmonic on the quarter disk. For x≥1/4 and b≥sqrt(2/5)>5/8, the secant ratio |log x−log b|/|x−b| is at most 3: below b it is at most log(5/2)/(3/8), and above b it is at most 1/b. Thus ||h−f||₂≤3sqrt E, where f(u)=−(1/2)log(2u).

2. On that quarter disk take ψ(z)=|z−1|²−r²/2, r=1/4. It integrates to zero against every harmonic h, by the circular mean rule. But it sees the deterministic curvature: f''≥8/25 there. If F(t) is the circular average of f on the circle of radius sqrt(t) about 1, differentiating and using f'(1+u)−f'(1) with u=sqrt(t)cos θ gives F'(t)≥2/25. Indeed averaging (f'(1+u)−f'(1))cos θ is at least (8/25)sqrt(t)/2, then divide by 2sqrt(t). Under normalized area the variable t is uniform on [0,r²]; covariance with t is nonnegative for any nondecreasing function (average (t−t')(F(t)−F(t'))). Therefore the inner product of ψ with f is at least (2/25)||ψ||₂². By Cauchy–Schwarz,

       3 sqrt E ≥ (2/25)||ψ||₂,    ||ψ||₂² = π r⁶/12 = π/49152.

   This would force E≥π/69120000>2^(−25). Contradiction.

The improvement comes from a radial zero-mean test against the *area* error, not a uniform approximation of the whole disk to a tiny tolerance. The bound still leaves the fixed-cap critical-density problem open.
