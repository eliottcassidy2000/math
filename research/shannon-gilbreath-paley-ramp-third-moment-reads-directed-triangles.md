# The third signed Paley ramp moment reads directed triangles

Let p=3 mod 4, A be a reflection-symmetric subset of F_p (A=c−A), and a=|A|. Write C for the nonzero nonsquares and N(z)=|{x∈A:x−z∈C}|, so the ramp shift uses z=−8h. Let t be the number of directed triangles in the Paley tournament induced on A. Then
```
Σ_(z∈F_p) (2N(z)−a)^3 = 24t−a³.
```
Thus the raw count histogram knows the exact induced triangle count, although its mean and variance only know a. The same identity holds with the opposite convention for Paley arrows.

## Proof
The reflection z↦c−z gives N(z)+N(c−z)=a−1_A(z), since each nonzero difference lies in exactly one of C and −C. Outside A the cube terms pair with opposite signs, including a possible fixed point. Inside A, N(z) is one of the two directed degrees d(z) in the induced tournament. Set w(z)=2d(z)−(a−1), which negates under reflection. Then the sum inside A is Σ (w−1)^3=−3Σw²−a. The number of transitive triples is Σ binom(d(z),2)=binom(a,3)−t, by counting each triple at its unique source (or unique sink). With Σd(z)=a(a−1)/2 this gives Σw²=a(a²−1)/3−8t. Substitution proves the formula.

For an arbitrary A the same result holds on averaging the two count histograms for A and −A: the pairing is then across the two experiments, not within one. For the two-ramp A defined by the nonsquare tests on X and 10−X, the single experiment has the required reflection with c=10. In normalized count coordinates (8N−4a)/√p the exact third raw moment is 64(24t−a³)/p^(5/2). This is the exact finite signed information behind the reflection strata, distinct from the absolute outlier moments.

At p=11, the reflection-symmetric sets A={±1,±2} and B={±1,±3} have identical mean and variance but 0 and 2 directed triangles. Their cube sums above are −64 and −16, respectively. Integer enumeration checked the identity across ramp sets and small symmetric four-sets for all primes 3 mod 4 through 103. Everything here is a finite-field wheel statistic, not rational rank or an occurrence of actual consecutive primes.

Archive links: [reflection strata and escaping outliers](https://github.com/eliottcassidy2000/abstract-structures/blob/e8f07687bd1b71cf434b8d5456ae580661ff7cf7/abstract-concepts/gilbreath-paley-joint-shift-semicircle-with-collision-outliers.md), [named overlap covariance](https://github.com/eliottcassidy2000/math/blob/c4a75074cb7859f86fbdc749c32bbdbc606b7c28/research/euler-gilbreath-paley-ramp-full-autocovariance.md), and [observation and gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md).
