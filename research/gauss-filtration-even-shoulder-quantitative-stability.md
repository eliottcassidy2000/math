# Quantitative stability through the even half-unit endpoints

Continue the [exact even shoulder](https://github.com/eliottcassidy2000/math/commit/9a356ee944974f1dcb004518ac5a0a232b530235) and [central odd stability](https://github.com/eliottcassidy2000/math/commit/19d73d10742394aa7373f1efe7794ebb746f7f8b). Write r=2m≥4 with every proper marginal independently uniform, c=m+η and 0≤η≤1/2 (reflect for the lower shoulder). Let ν be the given law and μ the modular law. Write ε for the shortfall of ν's atom at c from the exact maximum. Then
```
∫ dist(S,c+Z)^2 dν = O_m(ε^(1/3)).
```
Equivalently, keep the first r−1 weights fixed and correct only the last: its circular mean squared displacement has this bound, uniformly up to and including the endpoints. The exponent is not claimed sharp.

## Exterior comparisons

Let Q=[0,η)^r. For each i, condition on X_i=t≥η. The remaining odd problem is centered, with threshold c−t∈[m−1,m]. The integral of the conditional deficits is ε: the conditional upper bounds integrate to the global unit-band bound. Their quantitative rigidity gives on X_i≥η a coupling with μ restricted to X_i≥η, changing only one chosen coordinate j≠i, with integral squared circular movement O_m(ε). The odd constants are uniform across the central interval: the squared-polynomial witnesses have bounded degree and coefficients, distinct roots separated by 1, and a uniform bound of squared lattice distance by the polynomial on the bounded sum range. In particular the integral squared distance of S to c+Z on Q's exterior is O_m(ε), by summing over i.

Partition the exterior into disjoint slabs A_i in which i is the first coordinate ≥η. Consider any test consisting of a bounded monomial of degree at most two times an indicator of finitely many omitted-sum bands, each with a bounded number of endpoints. On X_i≥η use the above coupling. When the circular movement is at most ρ, the Euclidean movement is also at most ρ except when the target coordinate is within ρ of 0 or 1. Exclude the ρ-neighborhoods of the slab cuts and of the omitted-sum band boundaries, measured for the modular target. Their mass is O_m(ρ): each coordinate is uniform and each omitted sum, being the sum of independent uniforms, has density bounded by 1. The mass with circular movement >ρ is O_m(ε/ρ²). Outside these exceptional sets the slab and band indicators agree, and the monomial changes by O_m(ρ). Thus exterior test integrals under ν and μ differ by O_m(ρ+ε/ρ²)=O_m(ε^(1/3)), summing the finite slab partition. No conditional density bound is needed: the modular marginal on X_i≥η is dominated by the full modular law.

## Read the band, then bound the variance

For any omitted chart i, monomials excluding i times a test of its omitted sum have identical global integrals under ν and μ. Subtract the exterior estimate to get discrepancy O_m(ε^(1/3)) on Q for these tests. Under μ the omitted sums T_i always lie in the union of the bands (j,j+η] on Q. Consequently the ν-mass in Q where any T_i misses the union is O_m(ε^(1/3)) by the indicator tests. On the rest, all T_i lie in the same band: their differences are strictly smaller than η≤1/2.

In common band j the modular sum equals η+j. Expand (S−η−j)^2 into monomials and read each using an omitted variable. Its restriction to Q and the common band can be replaced by the omitted chart's band with only the already bounded exceptional mass. So its ν-integral is O_m(ε^(1/3)), as its μ-integral is zero. Sum over the bounded number of bands, add the exceptional mass, and add the stronger exterior bound. This proves the claim. At η=0 the exterior estimate alone suffices.

This quantitative support argument does not give total-variation convergence to the singular modular law or any cross-prime comparison.
