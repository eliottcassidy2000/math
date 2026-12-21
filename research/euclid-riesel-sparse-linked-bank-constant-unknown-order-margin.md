# A logarithmic linked bank gives constant margin for unknown clock order

[Lagrange's two-read result](https://github.com/eliottcassidy2000/math/blob/5924397b07ca1ab25eea96eef959543d247022fb/research/lagrange-riesel-unknown-order-sharp-linked-read-margin.md) gives sharp separation of order N⁻⁴ for the linked reads 1 and 2 at unknown order at most N. By spending O(log N) linked reads of greater stride, it is possible to separate all the same primitive models by an **absolute constant**. The necessary scale of the largest available stride is exactly N²; and the query count is also sharp in order.

A marked model consists of n≤N, a unit shear q≠±1, and a unit base frequency u; the readings are
```
F(j)=exp(2πi ju/n)+exp(−2πi ju/n)
    +exp(2πi juq/n)+exp(−2πi juq/n).
```
Identify models with identical signed angle multisets. Such equality recovers n (all fractions have reduced denominator n) and the shear up to sign/inversion. There are O(N³) candidate multisets counting all choices of u.

For two distinct models the difference is a sum of at most eight distinct characters with coefficients ±1 after literal cancellation. Their rational frequencies have circular separation at least N⁻². If j is uniform on 1,…,J, with J=ceil(64N²), the off-diagonal inner product of two different characters is at most N²/(2J), by the geometric sum and |sin πθ|≥2||θ||. With at most eight terms, the Gram matrix by row sums has eigenvalues at least 1−7/128. Thus E_j|F₁(j)−F₂(j)|²≥1, since the supports are unequal. As the absolute difference is bounded by 8, a uniform read has probability at least 3/256 of making the difference ≥1/2 (use 1/4+64 Pr(|difference|≥1/2) as an upper bound for the second moment). For any fixed upper order N, O(log N) independent strides from this one bank range separate all O(N⁶) candidate pairs with positive probability by the union bound. Removing duplicate strides retains separation. One such fixed bank therefore supports unknown-order and shear identification with any worst-case error strictly below 1/4 per read.

To see the stride scale is unavoidable, take two consecutive odd orders n and n+2 close to N, with the same shear q=2 and unit base u=1. They are inequivalent because their orders differ. Every linked read at stride j differs by at most C j/N² by the cosine Lipschitz estimate on the angle differences 1/n−1/(n+2) and 2/n−2/(n+2). Hence no bank constrained to strides o(N²), regardless of size, gives an absolute margin. This is numerical distinguishability in a finite torus spectral model, not a Riesel covering result.

## Matching read-count lower bound and redundant versions

For a constant separation η>0 in maximum-coordinate norm, a bank of B reads has all reports in [−4,4]^B. Subdividing each side into O(1+1/η) intervals of diameter <η bounds the number of distinguishable reports by that integer to the power B. There are Ω(N) inequivalent models even if only odd orders and the shear 2 are used. Thus B=Ω_η(log N): the sparse bank has the sharp read-count order too. The same packing bound applies to a deterministic adaptive bank under worst-case noise of radius η, by replacing each answer with its interval label, which produces a finite branching transcript.

The random construction can also ensure that a positive absolute fraction of coordinates separate every pair. Chernoff's bound does this in O(log N) samples: each pair has constant chance of separation at each independent read. Thus the same asymptotic read budget can tolerate an adversarially corrupted sufficiently small fixed fraction of reports on top of small uniform error. If distinct strides are required, the independent construction already has probability of any duplicate O((log N)^2/N²); for large N choose a sample that has neither defect.