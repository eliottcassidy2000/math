# A relative three-phase local law through the full sparse carousel band

2026-12-12. Extends [Shannon's interior saddle](shannon_carousel_rare_rank_three_phase_boundary_20261212.md) and the [bounded transition calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797054394145809). The three-phase factor is valid uniformly when its mass tends to zero, stays bounded, or tends to one. The relative error is O(1/s), with no exterior log loss.

Use j runs, a exceptional runs, surplus s=N−a>0, and the unique saddle 0<x<1 solving
```
     s=3j x³/(1−x³)+a x/(1+x).
```
Let γ=j x³/(1−x³), β=a x/(1+x), V=9j x³/(1−x³)²+a x/(1+x)². Let B have the binomial law with parameters a,x/(1+x) and define the exact phase probability M=3 Pr(B≡s mod 3). For s→∞ and x≤x₀<1 (uniform even as x→0), the exact composition count satisfies
```
   C = binom(j,a) · x^(−s)(1+x)^a (1−x³)^(−j)
                         · M / sqrt(2πV) · (1+O_(x₀)(1/s)).
```
If M=0 the count is exactly zero. The statement allows arbitrary growth of β, including β→∞ while remaining smaller than any power of s, and extends the principal conditioned counts used in the [sparse-run maximum laws](gauss_carousel_sparse_smith_rank_three_rung_maximum_20261212.md). No assumption of positive density for exceptional runs is needed.

## Geometric and binomial tilt

As in Shannon's factorization, after exponential tilt the count is the displayed nonprobabilistic factor times Pr(3G+B=s), where G is a sum of j independent geometric variables of ratio x³, independent of B. The variance V is comparable to s with constants depending on x₀, and the fixed-order cumulants of the sum are O_(x₀)(s): the geometric cumulants are O(γ) and the binomial ones O(β). Characteristic-function moduli obey the uniform bounds
```
       |φ_(3G)(θ)| ≤ exp(−c γ sin²(3θ/2)),
       |φ_B(θ)| ≤ exp(−c β sin²(θ/2)).
```
These follow directly from the single-factor moduli and x≤x₀.

## Literal treatment of rare phases when β<1

If β<1, γ is comparable to s. Conditional on B≡s mod 3, its first two moments are uniformly bounded even if that event is rare: for r=s mod 3 the ratio of the b=r+3h term to the b=r term is at most (ax)^(3h)r!/(r+3h)!, with ax bounded. If the base term does not exist the phase is empty. For a geometric sum at count q and δ=q−γ the centered local normal estimate is
```
    Pr(G=q) = [1+O((1+δ²)/s)] / sqrt(2π Var G),
```
as an absolute error bound of the indicated size, uniform in q. To see the improved error at small offsets, expand the centered Fourier integrand through the imaginary cubic term. Its integral against the cosine part vanishes; its sine part costs O(|δ|/s^(3/2)) using |sin(δθ)|≤|δθ|. The quartic and squared cubic errors integrate to O(s^(−3/2)); replacing the Gaussian factor by its central value costs O(δ²/s^(3/2)). Outside the central window the geometric modulus makes the contribution negligible. These estimates hold uniformly down to x→0 since the centered cumulants are O(γ) and the variance is comparable to γ. For large |δ| the displayed absolute error remains valid, also assigning probability zero to negative counts.

Apply this estimate at q=(s−B)/3 within the eligible residue. The conditioned second moment of δ is bounded, and V=9 Var G+O(1). This yields M/sqrt(2πV) with relative O(1/s), without dividing an approximation by a small residue mass. It also gives a marked local law: when β<1 the distribution of B under the exact fixed surplus is within O(1/s) in total variation of its original tilted binomial conditioned only on B≡s (mod 3). Use the same bounded conditional second moment to integrate the pointwise likelihood error.

## Three saddles with uniform relative error when β≥1

In this case M is bounded below uniformly. For β≥1 choose an initial subset of Bernoulli variables with mean in a fixed interval bounded away from zero and with at least two variables; its probabilities of 0,1,2 are each bounded below, since the individual success probability is ≤x₀/(1+x₀)<1/2. The rest only convolve the residue distribution. The ordinary central saddle contributes 1/sqrt(2πV) with relative O(1/s) by the usual even Gaussian integration, since the first cubic term is odd and all fixed cumulants are O(s). The centered Fourier window can be taken of width s^(−2/5).

If γ<s/6 then β>s/2. The binomial modulus alone kills every noncentral window and M=1+O(exp(−cβ)). Otherwise the geometric factor confines all mass to three windows about 0,±2π/3. If β≥K log s, its Bernoulli damping near the latter two makes their combined contribution O(s^(−3/2)), for K fixed sufficiently large, and M=1+O(1/s). It remains to handle 1≤β<K log s.

At θ₀=±2π/3, the contribution is
```
      exp(−isθ₀) φ_B(θ₀) / sqrt(2πV)
      + O( |φ_B(θ₀)| (1+β)² / s^(3/2)).
```
For details, write θ=θ₀+v. The geometric term is the central one, since it lies on 3Z. Divide the Bernoulli factor by φ_B(θ₀), and center it by exp(−iβv). Its logarithmic derivatives on a fixed small neighborhood are O(β), since 1+x exp(iθ) is bounded away from zero there. On |v|≤s^(−2/5) its expansion, after factoring the reference Gaussian exp(−(V−9 Var G)v²/2), is 1 plus a linear term O(β)v, with remainder O((1+β)²v²). This follows from Taylor and β|v|=o(1). The geometric cubic and that linear term integrate to zero separately against the even full Gaussian. The cross term is O(sβv⁴), and the pure geometric errors O(s|v|⁴+s²|v|⁶); integration gives exactly the stated remainder. Off this window the geometric modulus gives an exponentially small bound. Finally |φ_B(θ₀)|≤exp(−cβ), so the error is O(s^(−3/2)) with no logarithmic factor. The leading phases add to M by the roots-of-unity filter. Because M is bounded below in this case, this is also the required relative error.

Thus one formula joins the hard mod-three zeroes, the finite Poisson phase crossover, and the fully mixed one-saddle regime. The proof uses neither a fixed positive surplus ratio nor a fixed positive exceptional-run fraction.
