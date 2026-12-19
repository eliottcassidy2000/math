# Row activation is not an infinitesimal descent

The [fixed-strip objective](./absolute-shtuka-projective-fixed-strip-two-row-optimum.md) can be searched on a smaller domain, but it is not safe to continue a minimizer by infinitesimally adding the next row. This is the first explicit example of such a trap in the strip reduction.

For a width-H profile, put R_h=α_h/(2φ(h)), let g(u)=Σ φ(h)1_(|u|≤R_h), and write U(x)=∫log|x−y|g(y)dy. Consider the objective in the mass variables α. Adding mass to a positive row amounts to adding infinitesimal equal masses at the two interval endpoints, so the partial derivative is 2log h+2U(R_h). For a zero row the right derivative is 2log h+2U(0); the row's own contribution is O(α_h²|log α_h|). All these derivatives extend continuously to zero in each fixed simplex. At a simplex minimum active derivatives equal a multiplier λ; inactive derivatives are at least λ.

Every uniform centered interval has strictly increasing log potential on the positive ray: after dividing by its length 2R its derivative is (1/(2R))log((x+R)/|x−R|)>0 for x>0 (with the limiting integrable singularity at R). Hence U is strictly increasing. The multiplier equations imply the active rows are an initial interval, with strictly decreasing widths. If row j is active and h<j is absent, the h derivative at zero is strictly below the j derivative. For h<j both active, the smaller row label must have larger R to compensate the smaller 2log h. In terms of threshold Q=exp(λ/2−U(0)), all available h<Q are active and none with h≥Q are active. A boundary row at equality has zero derivative without carrying mass.

At the exact two-row optimum α₁=2/3, α₂=1/3, the radii are 1/3 and 1/6. The potential increment from the common center to R₁ is
```
U(R₁)−U(0) = (2/3)log 2 + (1/2)log 3.
```
Indeed the normalized interval increment at relative coordinate t=x/R is ((t+1)log|t+1|−(t−1)log|t−1|)/2. Use t=1 and t=2. Thus Q=2^(2/3)√3 lies strictly between 2 and 3, and the least inactive-row derivative excess is log 3−(4/3)log 2>0. Together with the positive tangential second derivative at α₂=1/3 this makes the two-row optimum a strict local minimum in **every fixed larger strip simplex**. The topology here is finite-dimensional; no uniform neighborhood in H is asserted.

Nevertheless it is not a global minimum for H≥3. For instance, at masses (1/2,1/4,1/4), interval lengths (1/2,1/4,1/8), the exact endpoint formula gives a normalized coefficient −1.6159253… (the endpoint formula is a finite rational linear combination of logarithms), whereas the local two-row minimum is −1.587208… . This is consistent with [the independent certified three-row comparison](./littlewood-projective-strip-three-row-disk-exclusion.md), which still puts the best width-three profile above the disk. Any continuation method that keeps only mass moves with negative first variation can get stuck already on the first nontrivial rung. The remaining comparison with all finite strips is open.
