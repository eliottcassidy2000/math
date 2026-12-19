# Uniform Frobenius orbits have a rank-one transition

Euler's [Haar point deficit](./absolute-shtuka-affine-period-stationary-deficit-law.md) samples a uniform point. A uniform **orbit** instead weights that point by the reciprocal of its orbit length. The two answers differ sharply: for a rank-one defect with an integral zero, **the p-period exponent of a uniform orbit, divided by precision, converges to Uniform[0,1]**. At rank at least two, a uniform orbit is still only O(1) p-digits short of the full degree, but with a different stationary tail.

More generally there is a sharp transition under weights period^(−γ) for any γ≥0. This is a one-prime finite-return result.

## Notation and the subcritical law

Use N=u p^s from the near-identity threshold, Q=M^N−I nonzero, and W=v_p(Q(X,1)) for the uniform point X of the d-dimensional affine register. Let v be the minimum affine defect valuation. At precision k write P_k for the exact period and D_k=s+k−v−v_p(P_k) for the p-deficit. From the point theorem, whenever W<k the p-exponent is s+k−W; the tame part is u apart from vanishing tame blocks. If W≥k the p-exponent is ≤s.

Suppose first the affine defect admits an integral zero, and let b≥1 be the rank of its linear part. Beyond the largest finite Smith depth the exact tail is Pr(W≥w)=C p^(−bw), where C=p raised to the sum of the finite Smith valuations. Weight each point at precision k by P_k^(−γ), normalized to a probability distribution. If γ<b, the joint law converges to tame part u and deficit W−v with the stationary W law tilted by **p^(γW)**. The normalizing mass before normalization is
```
E[P_k^(−γ)] ~ u^(−γ) p^(−γ(s+k)) · E[p^(γW)].
```
The same conclusion holds for every γ≥0 if the defect has bounded valuation (the affine congruence has no integral zero). For the proof, after multiplication by p^(γ(s+k)) the weights are uniformly bounded by u^0 p^(γW+γs), including the deep shell W≥k where P_k≥1. Pointwise they converge to u^(−γ)p^(γW). Apply dominated convergence and the exact pointwise deficit. At γ=1 this is uniform orbit sampling: each orbit contributes exactly one unit before normalization after summing 1/P_k over its own points. In the integrally solvable b≥2 case, a geometric point tail of ratio p^(−b) becomes a geometric orbit tail of ratio p^(−(b−1)).

## Critical weighting gives equal mass per active valuation

At γ=b each shell w<k in the geometric-tail range contributes the same mass
```
u^(−b) C(1−p^(−b))
```
after multiplying by p^(b(s+k)), if the tame factor is u. The correction from missing tame factors is O(1) *in total*, even though W need not be independent of the event. To see this, use the [exact-order blocks](./absolute-shtuka-affine-period-smith-shared-divisor-blocks.md). If a tame block i of dimension f_i and defect rank b_i vanishes mod p^k then it costs p^(−f_i k). The other blocks still jointly impose rank b−b_i on W≥w, giving probability at most C' p^(−f_i k−(b−b_i)w). Multiplication by p^(bw) and summation over w<k costs at most O(1): for b_i>0 use the geometric sum with f_i≥b_i; for b_i=0 use k p^(−f_i k). Sum over the finitely many tame blocks. The deep shell W≥k also contributes O(1), since its Haar mass is C p^(−bk) and its scaled weight is at most p^(b(s+k)). Finitely many initial shells cost O(1).

Therefore D_k/k and equally v_p(P_k)/k converge to Uniform[0,1] at the critical weight, with O(1/k) distribution-function error. The tame period is u with probability 1−O(1/k). The normalization is
```
E[P_k^(−b)] = p^(−b(s+k)) [u^(−b) C(1−p^(−b)) k + O(1)].
```
In particular when b=γ=1 one obtains the uniform-orbit claim and the orbit count
```
#orbits = p^((d−1)k−s) [u^(−1) C(1−1/p) k + O(1)].
```
For example at odd p, T(x)=(1+p)x has (p−1)k+1 orbits at precision k, exactly p−1 orbits per positive p-exponent below k and p fixed points. Uniform points concentrate near the longest period; uniform orbits spread across the whole logarithmic scale.

## Supercritical weighting

If γ>b, the probability of W≥k is C p^(−bk), and all those periods are at most N. This gives a lower bound of order p^(−bk) on the normalizing mass. The upper bound follows from summing the w<k shell weights p^(−γ(s+k−w)) against their Haar masses p^(−bw), plus the deep shell. It is again of order p^(−bk). Moreover the same sum over W≤k−J decays, after normalization, as O(p^(−(γ−b)J)). Thus at supercritical γ the p-period exponent is tight rather than growing with k. Together the regimes distinguish choosing points, choosing orbits, and deliberately favoring short returns.

## Archive connections

- [Erdős 50 tangent bootstrap](./fermat-erdos50-local-tangent-core-bootstrap-and-critical-atom-exclusion.md) distinguishes a global abundance bound from the mass at the critical rescaling. The critical affine weight similarly counts equal contribution per valuation shell rather than importing the point distribution.
- [Closed-gap isotonic allocation](./tournament-clock-closed-gap-mass-recovery-and-isotonic-allocation.md) retains the distribution of mass after a scalar return has been fixed. Here weighting inversely by period changes those masses while leaving every individual return unchanged.
- [Collatz procedural synthesis](../05-knowledge/results/collatz_procgen_20260922_synthesis.md) distinguishes actual maps from relaxed probabilistic models. The present transition is exact for local Frobenius clocks and does not assert a distribution law for Collatz or actual primes.
