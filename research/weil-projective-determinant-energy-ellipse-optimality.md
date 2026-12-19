# Ellipses minimize the projective determinant constant among bounded shape dilates

[Gauss's half-disk calculation](https://github.com/eliottcassidy2000/math/blob/fe2bbe5b57ce86bcb23b9251b133987e14af3806/research/absolute-shtuka-projective-primitive-disk-second-order-upper.md) gives the second-order constant log(π/6)−1. **No fixed bounded Jordan-measurable shape of positive area can improve that constant.** Take primitive points in its dilates, using just one representative per projective sign (take the shape in the upper half-plane). Equality holds only for half-ellipses centered at the origin, modulo sets of area zero. This says nothing yet about configurations not obtained by dilating a fixed shape, e.g. very thin families or outliers escaping every bounded normalized shape.

## Radial compression

Fix area A. For a uniform point in the shape, let μ=dθ/π on [0,π), and let f be the angular probability density relative to μ. In each ray the radial area is A f(θ)/π. Moving it to the interval from 0 to ρ where ρ²=2A f(θ)/π minimizes the mean of log r, because log r is strictly increasing and the radial measure is r dr. It leaves the distribution of the angle difference unchanged. In the filled region,
```
2 E log r = log(2A/π) − 1 + ∫ f log f dμ.
```
The lattice count is asymptotic to A R²/ζ(2). The containing-disk strip bound from Gauss gives uniform control of the singular determinant integral after truncation for any fixed bounded shape of positive area. Thus the second-order constant after radial filling is
```
log(π/6) − 1 + ∫ f log f dμ − Σ_(k≥1) |f̂(k)|²/k,
```
with f̂(k)=∫f exp(−2ikθ)dμ. Indeed log|sin(θ−φ)| has constant −log 2 and cosine coefficients −1/k in the doubled angle. One can first Abel-regularize the series; passage to the limit follows from log-integrability on the circle and boundedness of f. The factor ζ(2)/A from lattice count cancels the shape area in the radial term. Original unfilled shapes can only add a nonnegative radial excess.

## The exact angular inequality, with an elementary coefficient proof

For a holomorphic series A(z)=Σ_(k≥1) a_k z^k write exp(A(z))=Σ_(n≥0)c_n z^n. For each n use Cauchy–Schwarz on the partitions Σ k m_k=n in the expression for c_n. The two weights give
```
|c_n|² ≤ [Σ_(Σ k m_k=n) Π (1/k)^(m_k)/m_k!]
         [Σ_(Σ k m_k=n) Π (k|a_k|²)^(m_k)/m_k!].
```
The first bracket is 1, as its generating function is exp(Σ z^k/k)=1/(1−z). Summing over n proves ∫exp(2 Re A)dμ ≤ exp(Σ k|a_k|²). This is the circle exponential inequality often called the Lebedev–Milin inequality. Here all boundary expressions follow by uniform convergence: choose a_k=f̂(k)/k, which is summable by Cauchy–Schwarz since f is bounded. The variational entropy inequality ∫f log f ≥ ∫f g − log ∫exp(g) (relative entropy), with g=2 Re A(exp(2iθ)), then gives ∫f log f ≥ Σ |f̂(k)|²/k.

If equality holds in every coefficient bound, the proportionality at n=k between the term m_k=1 and the term m_1=k gives k a_k=a_1^k (also when a_1=0). With |a_1|<1 by positive-measure angular support, equality in relative entropy forces f proportional to exp(g)=|1−a_1 exp(2iθ)|^(−2). Normalizing gives the Poisson kernel. Conversely these coefficients give equality in both inequalities. The resulting radial-square law is proportional to 1/(1+|a_1|²−2 Re(a_1 exp(2iθ))), precisely the polar equation of a centered ellipse. Equality in radial compression requires each ray to be filled up to that radius almost everywhere.

For a direct check, take f=1+ε cos(2kθ); the excess over the disk is (ε²/4)(1−1/k)+O(ε⁴). The neutral quadratic direction k=1 is tangent to the family of ellipses; every other single harmonic has positive quadratic cost.

## Archive connections and boundary of the conclusion

[Shared multiscale probes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) motivates keeping the radial fill and the angular distribution on the same shape; separate averages do not establish this optimum. [Marked integral lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) separates the full integral packet from its limiting distribution, which here is why the primitive lattice density and the singular strip estimate are both needed. [Period vs. cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) suggests the remaining test: track whether a varying arithmetic packet can retain microscopic determinant gains invisible to the macroscopic angular law. This establishes the shape-dilate optimum, not the unrestricted discrete optimum or an arithmetic height conjecture.
