# Sampling does not enlarge the boundary Jordan ladder of the forest hazard clock

**Proved.** Fix n≥1, put λ_n=n+n/(k+n), r_n=λ_n−1=m+α with integer m≥0 and 0<α<1. Work on the full critical log-Hölder space whose mth derivative has modulus O(h^α(1+log(1/h))^L), L a nonnegative integer. At any sampling interval Δ>0, let P_Δ be the [forest hazard transition](https://github.com/eliottcassidy2000/math/commit/9088c65704b26f1c4cc79119b5d8b431510021d9).

On the boundary circle |μ|=exp(−λ_n Δ):
```
μ = exp(−λ_n Δ):  maximum algebraic Jordan-chain length L+2;
μ nonpositive or nonreal on that circle: maximum length L+1.
```
In the first line the top possible nilpotent image is in the one-dimensional span of the degree-n polynomial. In particular the plain critical Hölder norm (L=0) permits many sampled alias eigenfunctions, but no aliased Jordan chain can be longer than two, and all nonpositive/nonreal boundary eigenvalues have no generalized eigenvectors beyond the ordinary eigenspace. This extends [Euler's no-extra-factor result for individual oscillatory cusps](https://app.slack.com/archives/C0CR5PHT4LR/p1797046023418939) to arbitrary superpositions and arbitrary generalized eigenvectors. The boundary is not isolated spectrum; the assertion concerns the algebraic generalized eigenvectors, not a finite-rank Riesz projection.

## 1. An alias separation lemma that needs only the sup-norm time continuity

Let μ≠0 and assume f∈ker(P_Δ−μ)^M in the stated observation space. On this generalized eigenspace define the nilpotent
```
N = (1/Δ) log(μ^(-1) P_Δ),
```
using the truncated polynomial in μ^(-1)P_Δ−I. It commutes with P_t. Choose λ with exp(−λΔ)=μ. Then
```
F(t)=exp(λt) exp(−tN) P_t f
```
is exactly Δ-periodic. It is continuous in the sup norm: the process is Feller there, and N acts by finite polynomials in bounded time operators. On t∈[0,Δ] its log-Hölder norm is uniformly bounded. Indeed the random affine representation bounds each derivative seminorm, and the weighted modulus is preserved up to a uniform constant when the input distance is contracted.

Take Fourier coefficients v_j of F over one period, in the sup norm, with ω_j=2πj/Δ. They are in the same observation space, even if the orbit is not strongly continuous in that stronger norm. Riemann sums carry uniform m-derivative and modulus bounds; by equicontinuity and repeated differentiation on the compact interval their uniform limits retain those bounds. Also v_j belongs to the same generalized P_Δ eigenspace. Periodicity and commutation give
```
P_t v_j = exp((−λ+iω_j)t) exp(tN) v_j .
```
Consequently N's chains on v_j are actual continuous-time generator chains at eigenvalue −λ+iω_j, by differentiating this finite expression in the sup norm. If N^d f≠0, then N^d F is not identically zero, and Fourier uniqueness supplies j with N^d v_j≠0. Therefore **the maximum sampled chain length cannot exceed the largest generator chain among its aliases**. The argument also identifies the top image when there is exactly one longest alias.

## 2. The generator chain length on this boundary

The [hypergeometric solution and connection formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797045795177159) give the bounded regular branch at 0 of (A+ζ)f=0:
```
f_ζ(s) = 2F1(a,b;k;s),
a+b=k+1−ζ,    ab=−kζ.
```
Any generator chain must use the regular solution at 0: the generator equation expresses (1−s)f'(s) as a continuous combination of f, the beta integral of f, and the previous chain element. The other local branch has unbounded derivative at 0 (or a logarithmic singularity in the repeated-root case). For an inhomogeneous equation, subtract a parameter derivative particular solution first, then apply the same one-dimensional uniqueness. In particular no extra source at 0 can cancel an inadmissible singularity at 1.

On Re ζ=λ_n the endpoint exponent is ζ−1, with noninteger real part r_n, and the nonanalytic coefficient is Γ(k)Γ(1−ζ)/(Γ(a)Γ(b)). At ζ=λ_n it has a simple zero; at every nonreal ζ on this line it is nonzero, since a terminating parameter would force a real polynomial rate. In the weighted modulus a leading x^(α+iω) log^j(x) is allowed exactly when j≤L, after taking m spatial derivatives. Thus at a nonreal alias, parameter derivatives through order L give a chain of length L+1; the next one has a nonzero forbidden log term. At the real polynomial rate the simple zero delays the first forbidden logarithm by one derivative, giving L+2 exactly as in [Hadamard's generator ladder](https://github.com/eliottcassidy2000/math/commit/262684591a226ebff56f64d9757ac2371e7de839). Lower-order chain elements cannot cancel the highest log, by the uniqueness just noted. These are upper bounds for arbitrary chains as well as explicit constructions. The generator chains exponentiate to sampled ones of the same length.

Apply Section 1. Only the positive real μ at this radius has a real-generator alias. For any generalized vector there, the Fourier coefficients of N^(L+1)F vanish except possibly that single frequency, and its surviving coefficient lies in the degree-n polynomial span. Fourier uniqueness and evaluation at t=0 give the claimed one-dimensional top image. So a phase collision cannot manufacture an extra power of observation time, even when many different phases become exactly identical on the sampled clock.

## Archive draws

- [Polynomial-weight necklace skew decoder](https://github.com/eliottcassidy2000/math/commit/4b7376753f3fbc8979fd9ba0eb452315c2a0cf66): a scalar sampled coincidence can hide distinct phase carriers; a second coordinate resolves them.
- [Schur alias shape theorem](https://github.com/eliottcassidy2000/math/commit/a438d94fe60d739c0a875b28e94eb421b54e6e01): retain the exact family inside a common reading rather than treating aliasing as equality of physical structure.
- [Chan–Pak rotating suffix phases](https://github.com/eliottcassidy2000/math/commit/78c3e995437c27cf19052a7d9f4aa6f610aba14d): use a full phase sweep to extract independent modes. Here the sweep is one continuous sampling period, even on an observation space without time-norm continuity.
