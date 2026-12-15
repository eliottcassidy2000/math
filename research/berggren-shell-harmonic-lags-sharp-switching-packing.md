# Harmonic shell lags cannot all switch at their one-lag maximum

Use the [Berggren shell lag law](berggren-joint-shell-lag-transition-law.md) and the [independence of different fixed twists at shared shell indices](gauss-berggren-twist-shell-joint-independence.md). For each rank-one twist, write α for its irrational rotation angle on the witness quotient circle and β≈0.620415 for the one-parent interval length. The limiting switching frequency at lag h is s(h)=2 min(1−β,||hα||), where ||·|| is distance to the nearest integer.

Fix k≥2, and demand switching at each of the linked lags h,2h,…,kh, measured separately at those lags. The sharp supremum over positive integer h of the *smallest* of those frequencies is **2/(k+1)**. It is never attained. In particular lags h and 2h cannot both attain the single-lag maximum 2(1−β)≈0.7592; their optimal worst frequency is 2/3. The sharp supremum is unchanged if we ask for this simultaneously on any finite bank of distinct soluble rank-one twists.

For proof, set x=hα mod 1 and consider the k+1 points 0,x,…,kx on the circle. Some neighboring gap is at most 1/(k+1); it contributes ||j x|| for some 1≤j≤k (possibly by taking the still smaller complementary arc). Equality requires all gaps equal, hence x must be j/(k+1) with gcd(j,k+1)=1. These points attain the maximum on the relaxed circle, since 1−β>1/3. They cannot come from a nonzero integer multiple of any irrational α, but a dense rotation approaches them. The joint torus orbit for distinct twists is dense by the independence result, so all clocks can approach these relaxed optimizers simultaneously.

## Exact near-ceiling density

For ε>0 sufficiently small in terms of k, the natural density of candidate lags h with all k switching frequencies at least 2/(k+1)−ε is exactly
```
ε · Σ_{1≤j≤k, gcd(j,k+1)=1} 1/j.
```
For m distinct twists, requiring the same threshold on all mk individual switching frequencies raises this density to the m-th power.

Indeed compactness first restricts such x to disjoint small neighborhoods of the reduced fractions a/(k+1). Near such a fraction, the only active linear constraints come from j=b and j=k+1−b, with b the inverse of a modulo k+1: these are the multiples landing at the two nearest nonzero residues. Writing x=a/(k+1)+δ, the admissible interval for δ is [−ε/(2b), ε/(2(k+1−b))]. Sum its length over the reduced fractions and use the permutation of reduced residues given by inversion and sign. Equidistribution gives precisely the lengths (and their product in the joint torus). This concerns the minimum of k two-time switching frequencies as a function of a common lag parameter. It does not claim the joint frequency of k simultaneous switches at a given shell start, nor concern common real height cutoffs.
