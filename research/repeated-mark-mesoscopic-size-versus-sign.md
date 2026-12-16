# Three repeated squares have a fixed sign list; four already require a size mark

The [multiple marked-prime law](https://github.com/eliottcassidy2000/math/blob/4185dd89601974b3170ad0c1ba614b0235e57c023/research/multiple-repeated-primes-signed-reciprocal-mark-law.md) gives a signed first-order correction from S=sum 1/p over repeated marks. The [exact eventual two-squared-prime rule](https://github.com/eliottcassidy2000/math/blob/1186935ecb793044cf723db2f3be2da09296c6e7/research/two-squared-primes-exact-eventual-optimal-bit.md) keeps only two deficit configurations and the infeasible tail. This extends to three squared primes, but **at four** there is a real subpower scale where a predicted deficit turns positive before the support boundary.

## Fixed-tuple test, and its boundary

In the earlier notation let U be the product of the marked powers, R the w-mean of S, and r≥2 the fixed number of single-prime slots. Put L=log X and l=log L. For any sequence of marked tuples with S→S₀ and log U·l/L→τ∈[0,∞), the marked count has
```
  ν_X(tuple)/w(tuple) = 1 + [τ+(r−1)(R−S₀)]/l + o(1/l).
```
To check this uniformly, y=X/U has log y=L−log U=L(1−τ/l+o(1/l)). In the squarefree product asymptotic, replacing 1/log y by (1+τ/l+o(1/l))/L produces the displayed extra positive contribution. Meanwhile log log y=l−τ/l+o(1/l), which changes its powers only at relative order l^(-2). The one-forbidden-prime term is uniform: for primes ≤L² use A_(r−1)(y/p) with its shifted log, and for larger primes the trivial division by p is negligible. Intersections cost one additional power of l (or O(1) when r=2). Normalize by the existing total expansion. This is a feasible regime, not an empty-tail assertion.

For any finite core of repeated marks with reciprocal sum S_core>R, let one further repeated prime p→∞ with exponent a. The sign changes on the scale
```
 log p ∼ ((r−1)/a)(S_core−R) · log X/log log X .
```
Here the meaning is sign separation at any fixed margin on either side in the scaled height variable, not a claim of an exact finite crossover. At τ=0 it is negative, at τ>(r−1)(S_core−R) it is positive. Above and below can be realized on prime sequences by taking p near exp(t L/l) (even a factor-two window suffices). A fixed label-only suppression list would miss this change.

In contrast, if R exceeds the maximum reciprocal sum of m−1 distinct primes, all S>R configurations lie in a finite set, so their literal negative signs are eventually uniform. If none of the finite S near R equals R, all feasible S<R configurations are eventually positive uniformly. For the latter claim adapt the two-prime cutoff proof directly: at log y≥L/2 use the same uniform local expansion, whose expression with S fixed decreases in log y for large L; at log y=L the sign margin is bounded below by a fixed positive gap. When log y<L/2 and y is large, the entire exclusion list costs at most m A_(r−1)(y), so retaining three quarters of the unmarked main term beats the global reference by the log shrinkage. When y stays bounded, a feasible configuration contributes at least one, which already beats the decaying required fraction. Infeasible tuples remain negative by definition.

## Exact squared-prime examples

For m=3 squared primes, the reciprocal mean R_3 belongs to (1/2+1/3+1/23, 1/2+1/3+1/19). In particular it exceeds the two-mark maximum 5/6. Thus the exact eventual deficit configurations, besides infeasible tuples, are only {2,3,p} for p∈{5,7,11,13,17,19}. Any triple not containing both 2 and 3 has sum at most 1/2+1/5+1/7; the stated bracket decides all the others with a uniform gap.

For m=4 squared primes, R_4<31/30, the reciprocal sum of {2,3,5}. Therefore the family of tuples {2,3,5,p} genuinely changes sign in the subpower window above, with a=2. In particular any fixed four-prime list of deficits is not an exact description of the finite large-X optimum. This adds an archimedean scale to the signed arithmetic mark, not just the support cutoff.

A rational certificate for the stated comparisons is as follows. For P_j=sum_p p^(−j), use primes through 200000 (17984 primes). Sum floor(10^15/p^j) and bound the missing part and rounding upward by `17984+1+floor(10^15/((j−1)200000^(j−1)))`. Then with e_i the elementary symmetric functions of {p^(−2)}, evaluate
```
e_1=P_2, e_2=(P_2²−P_4)/2,
e_3=(P_2³−3P_2P_4+2P_6)/6,
e_4=(P_2⁴−6P_2²P_4+3P_4²+8P_2P_6−6P_8)/24,
R_m=(P_3 e_(m−1)−P_5 e_(m−2)+P_7 e_(m−3)−...)/e_m .
```
Use outward rational endpoints distributing across the expanded polynomials. The resulting R_4 interval is contained in (1.02377,1.02799); for R_3 even truncating at 10000 instead yields (0.87803,0.88450), sufficient for both comparisons. The identity for R_m comes from excluding the marked p in each e_(m−1), then summing its p^(-3) contribution.

This is a marked size/sign comparison, related to the [prime-19 size-price archive](https://github.com/eliottcassidy2000/math/commit/4bc10154e380258dcca8eb4bf66b2fc7b29382ef), the [exact comparison of CRT end signs](https://github.com/eliottcassidy2000/math/commit/31d5d65ce0a7b695272b355f0d3b9244a3170ac8), and the [signed arithmetic matching shores](https://github.com/eliottcassidy2000/math/commit/761dcd18071dcf0cdeb1c4809dc62b4a56c10f93). It is not a statement about consecutive primes.
