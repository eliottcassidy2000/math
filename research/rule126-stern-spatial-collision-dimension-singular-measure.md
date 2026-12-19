# The Rule 126 spatial measure has full support but is singular

December 19, 2026. This sharpens the [Stern/Pascal joint sampler](https://github.com/eliottcassidy2000/math/blob/6a7178df851dde9cfe1102a85e9a227a5e03ef0b/research/littlewood-rule126-dyadic-live-measure-stern-pascal-duality.md) of the fixed public single-cell Rule 126 orbit. All statements concern Rule 126, not Rule 30.

Let Y=sum of E_j 2^(-j), with independent uniform E_j in {0,1,2}, and X=min(Y,2−Y). The limiting spatial law μ of a live cell has support [0,1], is continuous and singular, and has exact dyadic collision dimension
```
D_2 = log_2(18/(5+sqrt(17))) = 0.9803999810...
```

## The finite panel gives the exact limiting masses, not just an approximation

Write 2^m Y = J + Y', where J is the integer from the first m hyperbinary digits and Y' an independent copy of Y. Symmetry and non-atomicity give floor(Y') uniform on {0,1}. Non-atomicity follows directly: conditional on the random indicators of whether each E_j falls in {0,1} or is 2, infinitely many binary digits remain independently fair, so the probability of any specified value is zero (binary values have at most two representations). Reflection of floor(2^m Y) at 2^m−1/2 folds it to the correct cell of X. This is exactly the finite sampler. Thus the cell indexed by x in [0,2^m) has probability C(x)/3^m, with C(x)=S(x)+S(x+1) by the [marked Stern formula](https://github.com/eliottcassidy2000/math/blob/2cabe41cf4b32fcfbd30a2248c262decc8a2cc26/research/rule126-dyadic-live-column-stern-brocot-count.md). All cells have positive mass, so support is full.

## Two states recover the whole second moment

For the Calkin–Wilf pairs (a,b) at depth m let A_m=sum(a²+b²) and B_m=sum ab. The children (a,a+b),(a+b,b) give
```
A_(m+1)=3 A_m+4 B_m,    B_(m+1)=A_m+2 B_m,    (A_0,B_0)=(1,0).
```
The collision numerator T_m=sum C(x)^2 is B_(m+1). It starts 1,5,23,105 and satisfies T_(m+2)=5T_(m+1)−2T_m. Therefore
```
sum μ(cell)^2 = (λ_+^(m+1)−λ_-^(m+1)) / (sqrt(17)·9^m),
λ_± = (5±sqrt(17))/2.
```
Taking log divided by −m log 2 proves the dimension formula. The dimension computation alone is not used to infer singularity.

## Singularity: one Fourier mode survives every dyadic scale

Let ν be the law of Y mod 1. It is ergodic for doubling: from the digit process, doubling modulo 1 drops the first digit, so ν is a factor of the independent digit shift. Its Fourier coefficient at integer frequency 1 is
```
product_(j≥1) [ (1+2 cos(2π/2^j))/3 ] ≠ 0.
```
Centering the digits at 1 gives this real expression since the resulting total shift is the integer 1. The first two factors are −1/3 and 1/3; every later factor is positive, with summable deficits. Doubling invariance makes the same coefficient recur at every power of two. Thus ν is not absolutely continuous, by the Riemann–Lebesgue lemma. In fact it is purely singular: pushforward by doubling preserves both the absolutely continuous and the singular parts, by the Lipschitz and piecewise invertible nature of the map. So their normalized versions would be separate invariant probabilities, contradicting ergodicity if both parts had positive mass. Finally ν is the symmetrization of μ under x↦1−x, by Y↔2−Y. Any nonzero absolutely continuous part of μ would give one for ν. The folding has no atom because Y has none.

Archive comparison: the [Calkin–Wilf/Berggren gauge](https://github.com/eliottcassidy2000/math/blob/b8e2a70db05f1e31f4acc2d5be3ab85f8cd9b4/01-canon/theorems/THM-4057-stern-brocot-depth-pullback-and-rational-edge-tournament-gauge.md) gives the state coordinates; the [fractal crossroads family](https://github.com/eliottcassidy2000/math/blob/b8e2a70db05f1e31f4acc2d5be3ab85f8cd9b4/05-knowledge/results/crossroads_family_20260926_fractal.md) distinguishes geometric support from a measure carried by it; and the [Habiro spectral-radius calculation](https://github.com/eliottcassidy2000/math/blob/b8e2a70db05f1e31f4acc2d5be3ab85f8cd9b4/05-knowledge/results/riemann_habiro_jet_spectral_radius_sharpness_20261210.md) is a separate model where the correct transferred state likewise makes the growth rate exact.
