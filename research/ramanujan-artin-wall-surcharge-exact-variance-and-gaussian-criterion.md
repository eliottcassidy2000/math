# Mandatory Artin walls: exact variance and a sharp Gaussian criterion

Use the [projected-cube sampler](https://github.com/eliottcassidy2000/math/blob/73421844d5a66c7618f14c7ab0bac76efe3e6cf4/research/artin-mandatory-wall-voronoi-projected-cube-mean.md) for the weighted zero-sum Voronoi cell. With m segment masses L_i, put S=ΣL_i, w_i=1/L_i, S_j=Σ w_i^j. For the same scaled surcharge Q as in that note,

```
Var(Q) = S₂/180 + S₁/(90 S) − (m−2)(5m−11)/(360 S²).
```

As the number of walls tends to infinity, the centered surcharge divided by its standard deviation tends to a standard Gaussian **if and only if**
`max_i w_i² / Σ_i w_i² → 0`.
Comparable segment lengths meet the condition; a single sufficiently short segment can violate it. These are probability laws of the Voronoi sampler. Interpreting that sampler as the limiting allocation error over bin counts still requires the rational independence assumption of the [mandatory-wall law](https://github.com/eliottcassidy2000/math/blob/68af9a43519dd89dfba6f79414a26fb109921ed4/research/hardy-artin-mandatory-wall-rounding-limiting-law.md) for each dimension, before taking the many-wall limit.

## Exact variance

Choose facet J with probability L_J/S, fix U_J=−1/2 and sample the other coordinates as independent uniforms on [−1/2,1/2]. Write c=1/S. The surcharge is Σw_i U_i²−c(ΣU_i)². Conditional on J it has three nonconstant types of terms: (w_i−c)U_i², −2c U_i U_j for unordered pairs of free coordinates, and cU_i for every free coordinate. The types and all distinct terms within each type are uncorrelated by independence and the vanishing of odd moments. Therefore
```
Var(Q | J) = Σ_(i≠J)(w_i−c)²/180
             + (m−1)(m−2)c²/72 + (m−1)c²/12.
```
The varying part of the conditional mean is w_J/6. Since E(w_J)=mc and E(w_J²)=cS₁, total variance gives the formula. For two walls this reduces to (w₁+w₂)²/180, as it must for the square of a uniform displacement.

## Both directions of the many-wall limit

Couple the facet sample to independent uniform coordinates V_i by replacing just V_J with −1/2, with J independent of all V_i. Put Y=Σ w_i V_i². The modification to Y has squared L² norm at most cS₁/16. The subtracted projection term c(Σ U_i)² has squared L² norm O(c²m²), by expanding the fourth moment of independent centered free coordinates and the fixed coordinate. Meanwhile Var(Y)=S₂/180, and Hölder gives S₂≥m³/S². Together with S₁≤√(mS₂), this shows (Q−Y−E(Q−Y))/√S₂→0 in L² for *all* segment arrays. The exact variance formula likewise gives Var(Q)/Var(Y)→1. Neither step assumes comparable segments.

It remains to test the weighted independent sum. If max w_i²/S₂→0, the summands divided by √Var(Y) are uniformly small and bounded, so the Lindeberg condition holds. Conversely its standardized third moment is a fixed positive multiple of Σw_i³/S₂^(3/2), since E[(V_i²−1/12)³]=1/3780. This is at least that constant times (max_i w_i/√S₂)³. The standardized fourth moments are uniformly bounded by expanding the independent sum, so convergence to a Gaussian would force convergence of the third moment to zero. This proves necessity too.

For an explicit failure, take total mass one, one segment of length m⁻² and the other m−1 lengths equal to (1−m⁻²)/(m−1). Its shortest segment dominates the variance, and the standardized law tends to the centered, standardized square of one uniform variable, not a Gaussian. Small irrational perturbations of these masses keep the same limit while meeting the bin-count equidistribution hypothesis.

The proof uses exact coupling rather than independent guesses about the constrained counts, as in the [shared-word atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/4f81f2f31a2f82200acdf1d380662eaba16dad12/abstract-concepts/phase-keys-and-common-suffix-masks.md): the global projection is a genuine dependence, even though it is negligible at this scale. This does not modify the original arithmetic mesh.
