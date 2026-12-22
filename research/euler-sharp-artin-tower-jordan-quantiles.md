# Jordan-block quantiles of the sharp integral comparison tower

This refines [the integral Jordan comparison](https://github.com/eliottcassidy2000/math/commit/b7f1adf3acc7027abbe366ce01faa1eb79c44412). Let a_i≥2 be fixed, G=∏x_i, γ=Σ_i 1/a_i, A=∏a_i and d≥2. Write N=multiplication by G. For l≥0 the rank of N^(n+l) is exactly
```
sum_{0≤e_i<a_i} binom(n−1−Σ_i floor((l+e_i)/a_i)+d,d),
```
where a summand is zero if n−1 minus the floor sum is negative. Indeed N^n identifies the marked core with R/(X_i)^n. Multiplication by G^l there sends the residue block x^e X^β to a distinct residue block and increases its total X degree by the displayed floor sum. Count the surviving β in the resulting simplex. The largest Jordan block consequently has length n+1+max{l≥0: Σ_i floor(l/a_i)≤n−1}; the zero residue gives the minimum floor sum and realizes the last nonzero power. For equal a_i=a this is n+a ceil(n/d).

There is also an asymptotic distribution. Choose a Jordan block uniformly, and divide its length by n. For fixed t≥1 the limiting fraction of blocks of length at least tn is
```
(1−γ(t−1))_+^(d−1).
```
For t<1 the limit is 1, since the rank differences through n are the full block count. For t≥1, put l=floor((t−1)n). The number of blocks with length greater than n+l is rank N^(n+l) minus rank N^(n+l+1). In the floor sum, passage from l to l+1 adds an integer Δ_e between zero and d; over all residue vectors its sum is Aγ, since coordinate i carries at exactly A/a_i residues. When 1−γ(t−1)>0, each difference of binomials equals Δ_e n^(d−1)(1−γ(t−1))^(d−1)/(d−1)! + O(n^(d−2)), for fixed t. At or beyond the cutoff the differences are bounded or zero. The total number of blocks is Aγ binom(n+d−2,d−1), so dividing gives the formula. Replacing the integer threshold by a neighboring one leaves the same limit. At a prime dividing the nonzero scalar P in the comparison P+G, the positive Smith valuations have this same distribution after dividing by n v_p(P).

The [divisor-board Ferrers staircase](https://app.slack.com/archives/C0CR5PHT4LR/p1797710070624509) supplies the quotient/remainder coordinates; the [Moore 400-coclique trade](https://github.com/eliottcassidy2000/math/commit/9de996f86ff03b87438885e12261a0c98a1513f3) motivates summing by named incidence branches; the [length/height tradeoff](https://github.com/eliottcassidy2000/math/commit/a22e3ff3c5218a1703380d09fe0809afcf105edb) distinguishes maximum thickness from the typical one. This resolves a distribution in the marked local model, not a global arithmetic height inequality.
