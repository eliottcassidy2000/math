# The moving wall is a positive Cauchy operator on a logarithmic interval

Take the limits in order: radius first, then the number of locations 2m with β/m→c>0, then c→0 or c→∞. Write Z_c for the centered side count in the [proportional-wall Hankel law](https://github.com/eliottcassidy2000/math/blob/9daf5b7e4d14af5d4d2bb7d76f14f9b306f23a2e/research/gilbreath-far-seam-proportional-wall-full-hankel-law.md). Set a=c/2, b=a+1, L=log(b/a).

**Result.** As c→0, log E exp(t Z_c) = t² L/(4π²)+O_t(1) for every fixed real t, and Var Z_c=L/(2π²)+O(1). With σ_c²=Var Z_c there is a uniform local CLT:

    sup_(k in Z) |σ_c P(Z_c=k) − exp(−k²/(2σ_c²))/sqrt(2π)| → 0.

Furthermore Z_c/L satisfies the large deviation principle at speed L with rate π² x². At the other end c→∞, P(Z_c=±1)∼1/(16c²) at each sign, and P(|Z_c|≥2)=O(c⁻⁴). None of these statements interchanges the m and c limits.

## 1. Resolve the exact half mesh as a positive density

On z=it the previous unimodular symbol is
`sqrt((a+z)(b−z)/((a−z)(b+z)))`, with branch positive at 0 and tending to 1 at imaginary infinity. Resolve its negative-time portion by the right-hand cut [a,b]. At r∈(a,b) the upper and lower boundary values are ±i ρ(r), where

    ρ(r)=sqrt((a+r)(b−r)/((r−a)(b+r))).

The reflection of the negative-frequency range onto L²(0,∞), using Laplace/Fourier identification of the Hardy halves, turns H_c into the positive operator K with kernel

    K(x,y) = π⁻¹ ∫_a^b exp(−r(x+y)) ρ(r) dr.

Indeed for s=x+y>0 the inverse transform with exp(−zs) closes to the right; the cut jump divided by 2πi gives the displayed density. Subtract 1 before closing, since it gives no cross-frequency term; the remainder is O(1/z), and the cut endpoints vanish on small detours (at worst an inverse square root). Equivalently the Cauchy transform of ρ/π with denominator r−z reproduces exactly the right cut, leaving the left cut in the Hardy-preserving part. This is the concrete [Laplace factorization](https://arxiv.org/abs/1403.3941) in this model. It gives K as a positive integral of rank-one operators e_r⊗e_r /π with e_r(x)=exp(−rx), trace finite since ‖e_r‖²=1/(2r). Also ‖K‖≤1 from the original projection and unimodular symbol. Its eigenvalues κ_j give independent symmetric {−1,0,1} variables with masses κ_j²/4, 1−κ_j²/2, κ_j²/4.

## 2. Both ends of the cut cost only O(1) at weak wall

Replace ρ by 1, calling the resulting operator K₀. The rank-one formula gives

    ‖K−K₀‖₁ ≤ (1/(2π)) ∫_a^b |ρ(r)−1| dr/r = O(1)   (a→0).

To see the uniform bound, write ρ=AB, A=sqrt((r+a)/(r−a))≥1, B=sqrt((b−r)/(b+r))≤1, so |AB−1|≤(A−1)+(1−B). In the first integral r/a makes the square-root pole integrable at 1, with integrand O(s⁻²) at infinity. In the second r/b gives a bounded integrand on (0,1) since 1−sqrt((1−s)/(1+s))=O(s) near zero.

The nonzero spectrum of K₀ is that of 1/(π(r+s)) on L²([a,b],dr), by swapping the two factors of its finite Laplace transform. Under r=ae^u and the unitary Jacobian square root this is exactly a compression W=P C P to [0,L] of convolution by g(u)=1/(2π cosh(u/2)). Its Fourier multiplier is sech(πξ), the [normalized Carleman multiplier](https://arxiv.org/abs/1511.04683). In particular W is a positive contraction. The boundary error satisfies ‖(I−P) C P‖₂² ≤ 2∫₀^∞ u |g(u)|²du=O(1).

For f(x)=x² or f(x)=log(1+sinh²(t/2)x²), the trace difference between f(K) and f(K₀) is O_t(1). For the log use ‖K²−K₀²‖₁≤2‖K−K₀‖₁ and the resolvent formula for log on positive operators (equivalently integrate along the positive line segment). The trace difference between f(W) and P f(C)P is also O_t(1): test Taylor's theorem on the spectral measure of C for each normalized W-eigenvector in the interval. The first moment equals that eigenvalue; the summed second central moments are exactly ‖(I−P)CP‖₂². The second derivative of f is bounded on [0,1]. Thus the answer, up to bounded endpoint cost, is simply the bulk trace

    (L/(2π)) ∫_R f(sech(πξ)) dξ.

For f=x² the integral is 2/π, and the variance is half the trace. For the log, put v=t/2 and u=πξ; the integrand is log cosh(u+v)+log cosh(u−v)−2log cosh u. Its integral in u is 2v², by taking two derivatives in v and integrating sech². The stated pressure follows. Since the normalized pressure is finite, differentiable and steep on all of R, the large deviation assertion follows by exponential tilting (the Gärtner–Ellis theorem).

For the local CLT the independent bounded summands obey the CLT as their total variance diverges. On θ∈[−π,π] the absolute characteristic function is at most exp(−2σ_c² sin²(θ/2)). Hence scaling θ by σ_c gives an integrable Gaussian majorant on the expanding fundamental interval; dominated Fourier inversion gives the displayed error uniformly in the integer k. No estimate at a single parity angle alone would imply this local law.

## 3. At strong wall the entire positive kernel has a rank-one limit

Put r=a+u, 0<u<1. Now ρ(a+u)=[(2a+u)/(2a+1+u)]^(1/2) sqrt((1−u)/u). Rescale x and y by a, using the unitary half-line dilation. The kernel of a times the dilated operator converges in trace norm to (1/2)e_1⊗e_1, by rank-one dominated convergence and ∫₀¹ sqrt((1−u)/u)du=π/2. The limiting operator has only one nonzero eigenvalue, 1/4. Thus ∑κ_j²∼1/(16a²), and the probability of two or more nonzero independent defect summands is O(a⁻⁴). This gives the single-defect equivalent and the stated tail. It matches the leading one-defect coefficient of the [strong-wall estimate](https://github.com/eliottcassidy2000/math/blob/6425d635d1fcd33c36f607bfd8ebec2d010ef1a9/research/hadamard-staircase-quadratic-wall-quartic-defect-correction.md) in its proper overlap-of-predictions sense, not as a uniform joint limit.

## Earlier seams used here

The [global signed Pascal-block interaction](https://github.com/eliottcassidy2000/math/blob/3e70839a4a94c9764408daebca20d6ee01b9038d/research/euler-staircase-signed-rectangle-global-side.md) replaces a moment expansion by an integral with known sign; the branch cut does the same for an entire operator. The [unequal-radius mark law](https://github.com/eliottcassidy2000/math/blob/0132fcaeb055329b3e1fee82e395e59900124a6b/research/gauss-staircase-marked-escapes-multiple-radii.md) separates charges already paid in normalization from roots still visible in the limit; here the endpoints are retained exactly before they are removed at bounded trace cost. The [carry-address law](https://github.com/eliottcassidy2000/math/blob/cfd7b199ddde9e83f72ea62b818c5a15ee5e12b8/research/gauss-gilbreath-carry-budget-spatial-fractal-law.md) also separates a scale address and a boundary correction, but is a different probability space. This fulfills the atlas's named determinant transport test, not actual prime adjacency or Gilbreath's conjecture.
