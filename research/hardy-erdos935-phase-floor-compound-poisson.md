# Near-floor matches have a compound-Poisson count, not just a no-hit law

This extends [Lagrange’s no-hit limit](https://github.com/eliottcassidy2000/math/blob/6bed18d1bf95daf1b7cb778a2504152442e4130b/research/lagrange-erdos935-phase-floor-return-law.md) for the dimension measure of the [capped-run register](https://github.com/eliottcassidy2000/math/blob/f5636913454832a6d114fc0919e0b95db379d406/research/gauss-erdos935-diamond-even-strip-run-dimension.md). Only *named prefix-cylinder matches* are counted. No assertion is made for arbitrary numerical distance thresholds or actual primes.

On the independent block clock let A=L^kR and B=R, which are distinct for k≥1. Write ρ=Pr(A)Pr(B), μ for the mean physical length of a block. At scale nρ^r→θ∈(0,∞), let Z count every branch time before n at which the prefix (AB)^r begins. Then Z converges in law to a sum of a Poisson number of independent geometric sizes. The Poisson mean is ν=θ(1−ρ)/μ, and the sizes have law Pr(G=j)=(1−ρ)ρ^(j−1), j≥1. In particular the limiting generating function and first two distribution parameters are

`E[z^Z] → exp(ν((1−ρ)z/(1−ρz)−1))   (0≤z≤1).`

The limiting law has mean θ/μ and variance θ(1+ρ)/(μ(1−ρ)). The void law is Lagrange’s; the variance-to-mean ratio sees overlaps that the void statistic alone does not tell apart from a smaller independent arrival rate.

## Exact cluster marks and asymptotic independence

A cluster begins at a copy of (AB)^r with no preceding AB. Its size is j exactly if the run contains r+j−1 copies of AB and is not followed by another AB. Away from the first two block positions this is a finite test of probability (1−ρ)^2 ρ^(r+j−1), since the tested pairs are disjoint. A shifted copy can overlap a given copy only on an even shift because A and B differ. In an even overlap the putative later start has a preceding AB and is not a cluster start. Thus any distinct cluster starts must be separated by more than 2r blocks. This also holds for different reported cluster sizes.

For any finite list of mark sizes, take joint factorial moments of their counts over N block starts with Nρ^r→θ/μ. Tests separated by more than 2r+2J+2 are independent if the largest size being tested is J. The close tuples number O_J(rN^(l−1)) for l starts. Either they are impossible, or their required first r pairs are disjoint, giving probability at most ρ^(rl). They make no contribution in the limit. Joint factorial moments therefore give independent Poisson counts of each fixed mark size, with means (θ/μ)(1−ρ)^2ρ^(j−1). The expected number of clusters with size above J is at most N(1−ρ)ρ^(r+J)+O(ρ^r); let J tend to infinity to discard those clusters in probability. A cluster crossing the last return boundary matters only if a match begins among the final two possible start positions or crosses that boundary in its AB-spaced offspring, so the boundary error is O(ρ^r). The initial two positions cost the same. Summing the independent counts weighted by their marks proves the generating function on the deterministic block clock.

For the physical clock bracket the random block count between (1−ε)n/μ and (1+ε)n/μ with probability tending to one, using the law of large numbers as in the void proof. The raw prefix-hit counts are monotone in the start bound, irrespective of the random clock's dependence on the words. Apply the deterministic limit at both bounds and let ε tend to zero. This proves convergence in distribution without assuming independence between the two clocks.

For the Fibonacci run cap k=1, ρ=φ⁻³, and (1+ρ)/(1−ρ)=φ. Thus the limiting return count has **variance/mean exactly the golden ratio**: the same number now controls clustering, not just dimension or the mean return exponent.
