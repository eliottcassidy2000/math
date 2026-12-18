# Compact full-dimensional infinite-density sets at the critical square scale for Erdős 50

The [sparse-prime Cantor construction](https://github.com/eliottcassidy2000/math/blob/9e76eb41ed59d1876ef4c6b08a1af85f8215c59c/research/weil-erdos50-full-dimension-explicit-no-finite-slope-set.md) with P_(j+1)=P_j^A, A>2, gives dimensions approaching one. A fixed factor at **A=2** gives a single compact dimension-one set in each open interval, and identifies its critical logarithmic Hausdorff gauge.

Let μ be the law of X=Σ_p B_p log(p/(p−1)) with independent Pr(B_p=1)=1/p, the logarithmic model of [Erdős 50](https://conjectures.io/problems/erdos50-erdos-50). In any open interval in (0,∞), choose a finite selected-prime prefix center lying in that interval and append one prime from each [P_j,2P_j], where

    P_(j+1)=64 P_j² .

Take the initial integer P_1 large enough that all tails stay in the interval. The resulting compact set C has infinite upper symmetric μ-density **at every point**, uniformly along r_j=4/P_(j+1). Moreover, for β*=1/(2 log 2) and the small-radius gauges

    h_β(r)= r exp(β [log log(1/r)]²),

one has Hausdorff h_β-measure zero on C if β<β*, and infinite if β>β*. In particular dim_H C=1 and C has Lebesgue measure zero. No assertion is made about the measure at the exact gauge β=β*, or about all points of the distribution.

## One fixed factor pays for all previous prime choices

Let x_j be the chosen sum through level j, including the fixed prefix. The deterministic remainder satisfies 0≤x−x_j≤3/P_(j+1), so is at most r_j. Prescribe precisely the chosen primes up to Y=P_(j+1), excluding the others. As in the [actual prime-core test](https://github.com/eliottcassidy2000/math/blob/1f633ca2fdaabf6a29a1c503b2d863ac19696904/research/erdos50-totient-tangent-test-and-gilbreath-dyadic-model.md), the residual random tail is independent, with mean at most 2/Y; with probability at least one half it lies in [0,r_j]. Both tails are nonnegative, so their difference is in [−r_j,r_j].

Write C₀=64. The exact product identity is

    ∏_(i≤j) P_i = P_j²/(P_1 C₀^(j−1)).

It follows by subtracting the sum of log scales from twice the current log scale at each step. Each selected p_i−1 is at most 2P_i. Mertens' product therefore gives, uniformly over x∈C,

    μ([x−r_j,x+r_j])/r_j  ≫  C₀^j/(2^j log P_(j+1))  ≍  (C₀/4)^j.

The suppressed constants depend on the fixed prefix and P_1, not the chosen primes. Thus upper density is infinite even on the critical square-growth scaffold.

## Compute the gauge, not just a dimension lower bound

Put L_j=log P_j. The number N_j of prefixes to level j satisfies

    log N_j = sum_(i≤j)(L_i−log L_i+O(1))
            = 2 L_j − (log 2) j²/2 + O(j).

Here the prime number theorem supplies the first line, and L_i=(L_1+log C₀)2^(i−1)−log C₀ gives the second. Each cylinder has diameter O(P_(j+1)^−1). Thus at that covering scale, log log(1/r)=j log 2+O(1) and the total covering cost for h_β tends to zero if β<β*.

For the lower bound choose each prime uniformly and independently in its block, producing a measure ν on C with cylinder weight 1/N_j. Children with distinct prime choices p,q at level i differ in their starting centers by at least 1/(4P_i²): the absolute slope of log(u/(u−1)) on [P_i,2P_i] is at least 1/(4P_i²), and the integer primes differ by at least one. Later tails can erase at most 3/(64P_i²). Thus any two level-j cylinders are separated by a constant times P_j^−2, by considering their first different choice. A ball of radius r between P_(j+1)^−1 and P_j^−1 meets at most O(1+rP_j²) such cylinders and hence has

    ν(B(x,r)) ≪ r P_j²/N_j,

since rP_j²≥1/64. Throughout that range log log(1/r)=j log 2+O(1). Consequently ν(B(x,r))/h_β(r) tends uniformly to zero for β>β*. The mass distribution argument then gives infinite h_β-measure (cover by increasingly small balls and sum their ν-masses). It also immediately gives dimension one because h_β(r)=o(r^s) for every s<1. By taking β=0 in the upper covering estimate we get Lebesgue measure zero.

The change of variable x↦exp(−x) is bi-Lipschitz on the compact sets in question, so both the gauge threshold and the density obstruction transfer to the totient ratio on (0,1). This is an explicit set of excluded centers, not a proof of Erdős 50 on its complement.
