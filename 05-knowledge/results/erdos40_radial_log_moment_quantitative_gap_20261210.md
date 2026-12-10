# Erdős #40: one radial log moment gives an explicit 4.5×10^-7 gap

**Result.** For the ordered representation cap R₀=2 floor(R/2)≥2 and c=liminf A(x)/√x,
```
π c²/4 ≤ R₀−1− (3/8)^6/6144.
```
The last term is approximately 4.5262×10^-7. The estimate is for bounded-sum sets and does not settle [Erdős #40](https://google-deepmind.github.io/formal-conjectures/src/FormalConjectures/ErdosProblems/%C2%AB40%C2%BB/). It sharpens [the finite-net gap](https://github.com/eliottcassidy2000/math/commit/5906ca1a2e7493e2d4b5d7b5a9ebcd236a86a8e4) and [Euler's three scalar readings](https://app.slack.com/archives/C0CR5PHT4LR/p1796924403442059): once a coarse zero exclusion is in place, there is no need to convert the area error into a precise uniform error. Test the logarithm against one mean-zero radial polynomial instead.

## Disk lemma

Write D={|z−1|<1/2}, r=3/8 and f(z)=(2 Re z)^(-1/2). For every holomorphic g on a neighborhood of D,
```
E = ∫_D (|g|²−f)² dA  ≥  π r^6 /12288.
```
It suffices to treat E below this target. Then ∫_D |g|²<1 by f≤1 and Cauchy–Schwarz. At any point within distance r+1/350 of 1, use a disk of radius 61/500 inside D. Taylor coefficients and area orthogonality on this smaller disk give derivative bound
```
|g'| ≤ √(2/π)/(61/500)^2 <54.
```
If |g|²≤1/4 somewhere on the closed r-disk, then within radius 1/350 about that point one has |g|²≤(1/2+54/350)^2; throughout that disk f>3/5. Their difference exceeds 1/6. It follows that E≥π/(350²·36), which exceeds π r^6/12288. Thus |g|²>1/4 throughout the r-disk and log|g|² is harmonic there. Also |log|g|²−log f|≤4||g|²−f| there.

Use the mean-zero radial test φ(z)=|z−1|²−r²/2 on the r-disk. The mean-value property gives ∫φ log|g|²=0. The circle mean of log f at radius t has the expansion
```
constant + t²/8 + a₂ t⁴ + a₃ t⁶ + …,  every a_j≥0.
```
This follows by expanding −(1/2)log(1+t cos θ); the odd powers average to zero. Each t^(2j), j≥1, has positive integral against φ, as can be seen by substituting s=t². Therefore
```
∫ φ log f ≥ π r^6/96,          ∥φ∥₂² = π r^6/12.
```
Cauchy–Schwarz applied to log f−log|g|² gives πr^6/96≤4√E√(π r^6/12). Squaring gives the asserted lower bound, a contradiction whenever E is below it.

## Transfer to the bounded-sum problem

Use the [centered Abel normalization](https://github.com/eliottcassidy2000/math/commit/9419f4410f7c7145158273c766061d053848e473), with L=R₀−1 and δ=L−πc²/4≥0, and assume δ<r^6/6144. For u∈[1/2,3/2], pass to large X and remove a common arc |θ|≤(M+1)/X. It lies outside even after the shift by the imaginary parameter for all z∈D. On its complement,
```
E_tail |G_X(z)|² = B(u)+o(1),
E_tail |G_X(z)|⁴ ≤ B(u)² + L B(u)²(1−2u B(u)²)+o(1),
1−δ/L−o(1) ≤ 2u B(u)² ≤ 1+o(1).
```
These are the same inequalities as in the Abel proof; the losses can be taken uniformly on this u-interval. In detail, the uniform cap bound controls the Laplace masses, the prefix lower envelope is uniform on a compact interval of damping, and one may use the same smooth negative-side cutoff in φ_u(t)=e^(−ut)χ(t). Its first two derivatives have uniformly bounded L¹ norms at any fixed cutoff, so a single Fourier truncation has uniformly small L¹ tail. First let X→∞ and then that approximation error tend to zero, choosing a slow common M(X). The fourth-moment cap and diagonal bound are likewise uniform. Enlarging the removed arc by 1/X handles every bounded imaginary shift without changing the tail mean by more than o(1).

Expand the variance on the trimmed circle about f(u)=(2u)^(-1/2). The extra fourth moment contributes at most δ B(u)²+o(1)≤δ+o(1). The squared difference (B(u)−f(u))² contributes at most δ²+o(1). Hence its normalized average over the remaining θ is at most 2δ+o(1) at each z∈D. Integrating over the disk of area π/4 shows that one θ has area error E≤πδ/2+o(1). For δ<r^6/6144 this is strictly less than the disk lemma permits. This proves the claimed coefficient.

The disk argument only needs a modest lower bound on the modulus before taking logs. It is the radial pairing, not a finer map of pointwise errors, that reads the non-harmonic part.
