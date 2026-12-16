# Product tilt has an exact crossover in the central mod-19 table wedge

2026-12-16. The [central eighth-wedge count](https://github.com/eliottcassidy2000/math/blob/4d99483c095d1d087dfe2e810497ddf7b231d8a8/research/heraclitus_collatz_mod19_central_wedge_exact_layers_aliquot_weights.md) distinguishes cell count from the a+b divisor sum. The [aliquot-weighted receipt compiler](https://github.com/eliottcassidy2000/math/blob/217d535d87a9cb4262e561b302064081a5affa58/research/aliquot-weighted-collatz-receipt-compiler.md) distinguishes a changed measure from changed legal receipts. Here the measure is (ab)^s, whose support is always exactly the **same** equal-entry cells. It has a sharp transition at s near zero.

## Three layers, one critical window

Use M=19k, N=2M±19, H=(M−1)/2 and L=MN/19 on the positive cells 1≤a≤b≤H, k odd and at least 11. The three ordered product layers are 0≤ab<M and tL≤ab<tL+M for t=1,2. Let F_M(s) be the fraction of total product weight (ab)^s on the wrapped layers. Put A=log(361/128). For every fixed real c,

    F_M((log log M+c)/log M) → A e^c / (1+A e^c).

For fixed s≤0, F_M(s)→0. For fixed s>0, F_M(s)→1. At every finite M the fraction is strictly increasing in s and goes from 0 to 1. In particular the unique exponent s_τ(M) giving fraction τ∈(0,1) satisfies

    s_τ(M) log M − log log M → log(τ/(1−τ)) − log A.

Proof: for t=1,2 put λ_t=2t/19. By the inherited uniform hyperbola count, the number of cells in wrapped layer t is (M/2) log(19/(8t))+O(M^(2/3)). Every product there equals λ_t M²+O(M), so for s in any bounded interval the layer's weight is its count times (λ_t M²)^s(1+O(1/M)). For layer zero, all factor pairs of a product n<M are present except (1,n) when n>H. Write G(x) for the unweighted cumulative count at x≤M−1. Uniformly, G(x)=(x/2)log x+O(x): the ordinary divisor hyperbola contributes half the ordered count, the square correction is O(√x), and removed boundary pairs are at most x. Discrete partial summation gives
    
    W_0(M,s) = M^(1+s) log M / (2(1+s)) + O(M^(1+s))

uniformly for s in any compact subset of (−1,∞). For s≤−1 the wrapped mass itself goes to zero while W_0≥1. Substitution gives the limits because M^s=e^c log M in the critical window and both λ_t^s→1. Strict monotonicity is the mean log-product gap between the two parts, both nonempty, and pointwise convergence of the strictly monotone curves implies the displayed quantile law. The same argument works if the inherited wrap counts have an o(M) error instead of the sharper O(M^(2/3)).

At M=190001, rounded predictions for c=−1,0,1 are 0.276, 0.509, 0.738; the convergence of the critical window is logarithmic. Weighting by the divisor sum a+b computes a different observable and is not interchangeable with raising ab to a power.

## Separate prime-wall check: a zero-run is not a positive-height run

On the 148933 consecutive primes through 2,000,000, use row 1 for raw neighboring prime gaps, and apply plain absolute differences thereafter. At depths 2,4,8,16,32 the longest mod-641 runs **including zero** have lengths 2,7,14,16,16. There is not a single positive multiple of 641 in those rows; the heights are bounded by the largest input gap, 132. At depth 8 the longest mod-41 run including zero is 14, but the longest strictly positive mod-41 run is 1. The corresponding mod-3 pair is 14 versus 8. Thus a cell count, a run of positive mass, and a run on a single modular board are different statistics even on the actual primes. Nothing here assumes the signed Pascal stencil governs the true wall.

Replay: sieve all integers 2≤n≤2,000,000 with Eratosthenes, form adjacent differences of consecutive survivors, and replace row R by |R[i+1]−R[i]|. Maintain one counter reset on R[i]%q≠0 and a second reset on either R[i]=0 or R[i]%q≠0, and record each row maximum of both counters. This finite audit is complementary to the [unconditional repetition of bounded-span congruent prime patches](https://github.com/eliottcassidy2000/math/blob/63142ef74c75260e34b7692abaa0f969096572c2/research/collatz-fermat-factor-641-receipt-clock-and-prime-run-obstruction.md): the repeated exact finite patch may have positive entries, but theorem alone does not require a long positive-height run at every specified depth.

Archive connections: the [square-diagonal seam](https://github.com/eliottcassidy2000/abstract-structures/blob/07fded0a9e043dd092dfadb7b0558b7312590373/abstract-concepts/mod19-square-diagonals-and-aliquot-core-guards.md) retains six phase coordinates rather than mass; the [pairwise join counterexample](https://github.com/eliottcassidy2000/math/blob/79f22f0cceb0b9941b650242918dde5d79d622cf/research/aliquot-prime-core-pairwise-joins-do-not-glue.md) retains the exact target rather than overlap size; the [ready-made Pascal return](https://github.com/eliottcassidy2000/math/blob/77b1d2f823140d8211974e33e3e4dfe19d84906d/research/fermat-641-five-return-periodic-pascal-lift-obstruction.md) demands nonzero residue, which a zero-run never supplies. None of these weights adds an orbit receipt.
