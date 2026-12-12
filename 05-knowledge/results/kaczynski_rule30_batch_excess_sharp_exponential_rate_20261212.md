# The sharp geometric rate at which batched Rule 30 reads approach feedback

2026-12-12. Continue [Euler's batch threshold and contraction](https://app.slack.com/archives/C0CR5PHT4LR/p1797051143777019), [Shannon's fair-input batch laws](shannon_rule30_fair_mask_exact_round_read_densities_20261212.md), and [the weighted endpoint optimum](kaczynski_rule30_biased_optimal_literal_reads_fluctuation_20261212.md). This is the fixed iid or stationary one-step Markov OR-mask problem, not the separate near-periodic asymmetric-slip limit.

Let g_R be the limiting optimal read density with R adaptive batches minus the full-feedback optimum. On a fair iid row,
```
        (9/1664) (9/16)^R ≤ g_R ≤ (1/6) (9/16)^R     (R≥1).
```
Moreover g_R/(9/16)^R is nonincreasing and converges to a **strictly positive** constant. Thus the two-endpoint contraction exponent really is sharp; the first failing gap length alone underestimates it.

More generally for iid ones probability p and zeros probability q=1−p, replace 9/16 by **(1−q²)²**. For a stationary positive binary Markov chain with a=P(1|0) and b=P(0|1), replace it by **[1−b(1−a)]²**. In all three cases there is a positive finite leading constant after normalization (not evaluated here).

## A first interior batch has a uniformly positive conditional debt

Consider one free interval with hard exclusion of adjacent hidden zeros, fugacity λ>0, and total mass W_n. Recall W_(-1)=W₀=1 and W_n=W_(n−1)+λW_(n−2). In the sequential feedback problem, querying an interior vertex with l,r≥1 free sites on its two sides incurs exact weighted excess λ² W_(l−2)W_(r−2) against an optimal endpoint query and optimal continuation. Its normalized excess is at least
```
                c_λ = λ²/[(1+2λ)²+λ(1+λ)²] .
```
Indeed W_(l+r+1)=W_l W_r+λ W_(l−1)W_(r−1), and W_(l−1)/W_(l−2)≤1+λ, W_l/W_(l−2)≤1+2λ, uniformly for l≥1. Equality of both bounds holds at l=2, so the uniform first-interior debt is sharp. At fair input c₁=1/13.

Given any R-batch algorithm, simulate its queries sequentially. At the first batch containing a current interior site, query one such site first, then finish the batch in any order, skipping replies already forced and passing them to the original algorithm as if read. Before that first interior batch the single free interval has only been reduced from its endpoints; its conditional posterior is still precisely a homogeneous weighted path. The simulated algorithm never costs more than the batched algorithm. By the sequential optimum's conditional Bellman identity, the total expected excess of any simulation is the sum of its nonnegative one-query excesses. Thus it pays at least c_λ times the probability that there is a first interior batch. This argument also works if a strategy uses randomness or learns about other independent intervals between its batches.

## The decisive obstruction is the number of ones, not the interval length

Let t be the number of ones in the original free interval, so hidden zeros are the selected vertices. Before the first interior batch an endpoint-only batch can certify at most **two ones**. Each endpoint query either reads a one or reveals a zero that can force at most its one still-free neighbor. This remains true if both endpoints are adjacent and some queries become redundant. No other unknown site is forced by an independent-set posterior with full support. Consequently **every input with t≥2R+1 necessarily sees an interior batch**. This includes long inputs with some zeros, not just the shortest all-ones obstruction.

Write D_R(n) for the weighted excess on an n-site interval. The argument gives
```
 D_R(n) ≥ c_λ Σ_(k : n−k ≥ 2R+1) binomial(n−k+1,k) λ^k .
```
The binomial counts k isolated zeros inserted in the n−k+1 gaps between and around the ones. Now sum using the actual gap weight for the source law. In general the contribution to per-site excess from n free sites is K z^n D_R(n), for constants K>0,z>0:
- iid with ones probability p: z=p, λ=q/p, K=p²q⁴.
- one-step Markov: z=1−b, λ=ab/z² and K is the zero-edge density bd/(a+b) times abd z, with d=1−a, by [the exact Markov gap law](kaczynski_rule30_markov_memory_threshold_and_exact_cost_20261212.md).

Set ρ=z(1+λz), so ρ<1 for either source. Swapping from n,k to t=n−k,k evaluates the entire lower sum:
```
 g_R ≥ K c_λ Σ_(t≥2R+1) z^t (1+λz)^(t+1)
     = [K c_λ(1+λz) ρ/(1−ρ)] · (ρ²)^R .
```
For fair input this is exactly the lower constant 9/1664. The proof sums exponential-length fibers with their true weights; they are not represented by the first failing interval alone.

## Matching upper rate and convergence of the leading constant

For R≥2 and n≥4, issue the two endpoint queries as the first batch. They do not pin one another, and cost no excess compared with performing the same two endpoint queries sequentially. The four residual lengths are n−2,n−3,n−3,n−4 with respective fugacity factors 1,λ,λ,λ². Therefore
```
 D_R(n) ≤ D_(R−1)(n−2) + 2λ D_(R−1)(n−3) + λ² D_(R−1)(n−4).
```
At n≤3 perfect feedback cost is attainable in two batches. Summing gives the exact contraction g_R≤(z+λz²)² g_(R−1)=ρ² g_(R−1). For fair input, g₁=13/32−5/16=3/32, giving the upper constant 1/6. The normalized sequence is nonincreasing by the upper inequality and bounded below by the positive constant above, and hence converges. The required gap laws are regenerative for either source; endpoint effects on a finite window vanish in the limiting densities. The result does not determine the leading constants, nor require that an optimal many-batch strategy keep using only endpoints on the long fibers that drive the rate.
