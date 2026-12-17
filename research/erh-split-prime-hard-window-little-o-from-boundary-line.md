# From the origin germ to the full boundary: little-o hard split-prime windows

The [source-germ smoothing](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3a087f2b9c9761d1f28473172b98922d4a2c3ca0/research/erh-split-prime-window-logarithmic-error-from-local-analyticity.md) reaches O(1/a) on a hard interval in log-prime coordinates. For a fixed Galois number field L of degree n one can obtain **o(1/a), uniformly over b≥a**, by using every finite frequency band, rather than a single disc at zero. No quantitative zero-free region, Chebotarev remainder, or ERH is needed. This is a qualitative fixed-field argument, not a claim of a new best prime error bound.

Consequently, for every fixed positive C, the windows from exp(a) to exp(exp(n)a−C) and exp(exp(n)a+C) eventually have reciprocal masses strictly below and above one, respectively. The log-coordinate location where mass first reaches one is exp(n)a+o(1). The sign at exp(n)a is still not decided by this argument. Fixed log-length intervals [a,a+h], h>0, have mass asymptotic to h/(na).

## Boundary input, independently of prime counting

Put μ=Σ(1/p) δ_(log p) over unramified completely split rational primes, ν=1_[1,∞)(t) dt/(nt), and ρ=μ−ν. For Re s>1 the Euler product gives log ζ_L(s)=n Σ_split p^(−s)+H(s), with H holomorphic on Re s>1/2: the factors not in the displayed sum have norm exponent at least two or come from finitely many ramified primes. The pole at 1 is simple. At 1+iy, y≠0, nonvanishing follows by the Euler-product inequality
```
|ζ_L(σ)^3 ζ_L(σ+iy)^4 ζ_L(σ+2iy)| ≥ 1   (σ>1).
```
Its logarithm is a sum with factors 3+4 cos θ+cos 2θ=2(1+cos θ)^2. A zero at 1+iy would make the product tend to zero, since the pole contributes order −3, the hypothesized zero contributes at least 4, and ζ_L is regular at 1+2iy. This uses meromorphic continuation and the simple pole, not a counting theorem. On any compact segment of the imaginary axis the Laplace transform of ρ therefore has a smooth boundary value: at the origin the logarithms cancel as in the source-germ proof, and at other points use local branches continued from the right. No uniform strip in frequency is claimed.

## A shrinking edge constant with a fixed band first

Choose an even, nonnegative Schwartz kernel K of integral one, positive near zero, with smooth Fourier transform of compact support. Fix R>0 and take K_R(t)=R K(Rt). Positivity and the source germ give μ([0,u])=O_L(log(2+u)), so ρ is tempered. The boundary input makes K_R*ρ Schwartz for each fixed R, and dominated convergence on the density side gives
```
(K_R*μ)(t) = (1+o_(L,R)(1))/(nt)   (t→∞).
```
For an interval centered at t of length c/R, positivity of K_R on that interval gives μ mass ≤C/(nRt) for all sufficiently large t, with c,C independent of R (the starting t is not uniform in R). ν satisfies the same bound.

For a hard interval [a,b], smoothing changes its indicator by at most the two kernel tails U(R|t−e|), e=a,b, where U(u)=∫_|v|≥u K(v)dv. On t≥e/2, divide the axis into pieces of length c/R and sum the strong local bound against the rapidly decreasing tail: the result is at most C_K/(nRe), uniformly in e large at fixed R. On t<e/2 the cumulative log bound and Schwartz tails give o_(L,R)(1/e). The smoothed signed difference is the integral of K_R*ρ over [a,b], hence o_(L,R)(1/a) uniformly in b≥a. It follows that
```
limsup_(a→∞) a sup_(b≥a)| μ([a,b]) − (1/n)log(b/a) | ≤ C_K/(nR).
```
Now let R tend to infinity **after** taking the limsup. This proves the claimed little-o and explains why the single-disc oscillatory counterexample is excluded: its nonzero-frequency boundary singularities prevent us from sending R to infinity. The role of the [marked-edge atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/README.md) is to keep the physical endpoint error separate from decay of the interior smoothed trace. This is neither a Lean replay nor an improvement to ERH.
