# Intermediate gcds in the two-star entropy law

The [two-star entropy calculation](https://github.com/eliottcassidy2000/math/blob/e0ca4fe34e10de52841cec00008dd5dc0acf9ecc/research/singleton-two-star-cover-entropy-limits.md) distinguishes the nearly equal coprime case from the exactly equal case. Between them are explicit, non-product laws. This continues uniform **demand** sampling (not the [different measure on labeled covers](https://github.com/eliottcassidy2000/math/blob/e539f6c218175ab6f3bdd4912b923f701f64da8c/research/riemann-two-star-verifier-fiber-entropy-two-measures.md)).

Fix coprime positive A,B and put a=gA+1, b=gB+1, letting g→∞. Set P=a+b+2. Sample a gap residue uniformly in the stabilized period. With H the binary entropy in nats and M its number of labeled optimal covers,
```
 (log M)/P  ⇒  ρ H((I+U)/A) + (1−ρ) H((J+1−U)/B),
 ρ=A/(A+B),  I uniform on {0,…,A−1},  J uniform on {0,…,B−1},
 U uniform on [0,1]; I,J,U independent.
```
The two continuous leaf fractions share the reflected subcell coordinate U. A=B=1 recovers the equal-star law. If both A and B are large in the displayed family, replacing the common subcell coordinates by independent ones moves the two fractions by at most 1/A and 1/B, respectively.

**Why.** The [finite fiber polynomial](https://github.com/eliottcassidy2000/math/blob/bd273f672a1f04a3e7a14257cd25bcb62771ce49/research/singleton-two-star-one-extra-cover-fiber-polynomial.md) reads i+aj modulo Q=ab−1. The accessible residues are exactly 1 mod g, and the constraint in the leaf grid becomes i+j≡1 mod g because a≡1 mod g. In the interior grid 0≤i<gA, 0≤j<gB, write i=gI+s, j=gJ+t, with 0≤s,t<g. Taking s uniform and t=(1−s) mod g gives exactly the uniform constrained grid. Its residue address i+aj does not wrap and is injective. Boundary pairs have i∈{gA,gA+1} or j∈{gB,gB+1}; congruence restricts their number to O(A+B), versus gAB interior pairs. Drop their affected residues and the single exact level; the dropped mass tends to zero. On the remaining residues the two heavy shores supply twice the single binomial product. Uniform log-binomial entropy gives the limit and moment convergence. The phase pair (s/g,t/g) tends to (U,1−U): outside s=0 or 1 the difference from reflection is exactly 1/g.

**Variance and a quantitative intermediate correction.** Let f_m(u)=m⁻¹Σ_(i=0)^(m−1) H((i+u)/m) and σ²=7/12−π²/18. Each leaf fraction is marginally uniform, so the mean is 1/2 and the variance is
```
 (ρ²+(1−ρ)²)σ² + 2ρ(1−ρ) Cov(f_A(U),f_B(U)).
```
The covariance is strictly positive: the f_m are symmetric, strictly concave and increasing up to 1/2, so they are strictly comonotone on the folded interval [0,1/2]. Explicitly apply the two-independent-copies formula for covariance there. Moreover, as A,B→∞ after forming these limit laws,
```
 Cov(f_A(U),f_B(U)) ~ (log A log B)/(180 A² B²).
```
Indeed f_m''(u)=−m⁻²Σ_(i=0)^(m−1)(1/(i+u)+1/(m−i−u)). The sum is 2 log m+O(1+1/u+1/(1−u)), by comparing the nonsingular harmonic terms to integrals. Integrate twice from 1/2 using f_m'(1/2)=0; the singular terms contribute a uniform O(m⁻²) because the second integral cancels their endpoint singularity. Since the mean is 1/2, one obtains f_m(u)−1/2=(log m)/m² ·(1/12−(u−1/2)²)+O(m⁻²) uniformly. The variance of (U−1/2)² is 1/180.

**Parity of the entropy ceiling.** The largest normalized log fiber, not just its typical law, converges to H(floor((A+B)/2)/(A+B)). On the limiting lines the weighted mean of the two leaf fractions is (I+J+1)/(A+B). Concavity bounds the weighted entropy by H at the grid point closest to 1/2. Equality is attained by taking the two fractions equal to that point: their scaled fractions have opposite fractional parts, with the endpoint convention U=0 or 1 if both are integral. For the upper bound on finite maxima, even exceptional leaf pairs have i+j≡1 mod g, so their weighted mean differs by O(1/g) from that same integer grid; apply concavity and uniform log-binomial entropy. Each residue has only O(1) contributing pairs (at most two quotient lifts and two representations per lift for large g), hence summing causes only O(1) extra log-count. The lower bound follows from the limiting law, whose support reaches this point. Thus two odd reduced imbalances keep the log 2 ceiling, while opposite parity strictly lowers it even as g diverges.

Replay: evaluate the finite fiber polynomial for (A,B)=(1,1),(1,2),(2,3),(3,5),(5,7), g=8,32,128. The g=128 normalized maxima in order were 0.6700083, 0.6213275, 0.6625519, 0.6859916, 0.6880967, compared with the limiting ceilings 0.6931472, 0.6365142, 0.6730117, 0.6931472, 0.6931472. These depend on the lattice sampler of labeled optimal covers, not Rule 30 phases.