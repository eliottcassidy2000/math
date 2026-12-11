# Two reversal budgets make doubly regular neither a minimum nor a maximum

**Proved at every admissible order n≥7.** Given any doubly regular reference D, there is a single exchangeable arc-reversal law, a mixture of two uniform fixed-count laws, under which one regular tournament has strictly lower expected seventh adjacency trace than D and another has strictly higher expectation. The smaller competitor is D with one directed triangle reversed, and the larger is the carousel. In contrast, independent flips keep D minimal, and certain fixed counts make it maximal. The comparison is about closed seven-walks, not simple cycles.

## The exact sixth-degree statistic

Use the [Hadamard–Hardy signal identity](hardy_tournament_fixed_count_arc_flip_seventh_trace_reversal_20261211.md). Write M=binom(n,2), let μ_j be the expectation of the product of j distinct reversal signs, and let t_i be the squared skew-adjacency eigenvalue magnitudes off the constant line of a regular competitor. Put L=Σ(t_i−n)² and θ=Σ t_i(t_i−n)²/L when L>0. With Δ=competitor minus D and F the seventh trace, the update is
```
128 ΔE F / (7L) = (5n−16) μ4 + (θ−3n+11) μ6.
```
The identity follows by the homogeneous degree-4 and degree-6 parts of the independent-flip polynomial, since exchangeability simply replaces each ρ^j by μ_j. We select μ4=0 and μ6>0.

## Two exact budgets

The sign imbalance d=M−2f is odd, since existence of D forces n≡3 mod 4. Use d=1 and d=d_* nearest to sqrt(M) among positive odd integers. Let u=d² and P_j(d)=(M)_j μ_j(d). Expanding (1+z)^(M−f)(1−z)^f gives
```
P4(d) = u²−(6M−8)u+3M(M−2),
P6(d)+5(M−5)P4(d) = (u−1)(u²−(10M−16)u+15M(M−2)).
```
At d=1, μ4(1)>0 and μ6(1)/μ4(1)=−5/(M−4). At d=d_*, μ4(d_*)<0 and μ6(d_*)+5μ4(d_*)/(M−4)>0. For n≥11, M≥55 and u/M∈[2/3,4/3]; the convex first polynomial is negative at both endpoints, and the quadratic in the second line is at least (5/3)M²−30M>0 throughout. For n=7 take d_*=5 and check directly. The second line is exactly the numerator after putting μ6(d)+5μ4(d)/(M−4) over (M)_6.

There is a unique mixture weight in (0,1) making μ4=0, namely weight −μ4(d_*)/[μ4(1)−μ4(d_*)] on d=1. At these weights μ6>0 by the second inequality. For n=7, put probability 47/92 on flipping exactly 10 arcs and 45/92 on flipping exactly 8 arcs, uniformly within each count. Then μ6=2640/[92 binom(21,6)].

## Competitors on opposite sides of the sixth-degree threshold

**Triangle reversal: θ=n exactly.** Let S be the signed adjacency of D. On the orthogonal complement of 1 it has S²=−nI. For a directed triangle, let W be its two-dimensional space of vectors supported on the triangle and summing to zero. In W⊕W^⊥ (within the orthogonal complement), the compressed triangle block K of S is a two-dimensional skew matrix with K²=−3I. Reversing the triangle adds E=−2K on W, zero elsewhere, preserving regularity. The centered square −(S+E)²−nI is block off-diagonal: its W block is −(K(−2K)+(−2K)K+4K²)=0, and the other diagonal block is also zero. If H is the off-diagonal block of S from W^⊥ to W, then HHᵗ=(n−3)I on W by S²=−nI; the changed square's off-diagonal block is 2KH. Its two singular values are sqrt(12(n−3)). Hence the changed squared magnitudes are n±sqrt(12(n−3)), each twice, and all others equal n. In particular L=48(n−3)>0 and θ=n. Therefore θ−3n+11=11−2n<0.

**Carousel: θ=(2n²−4n−5)/5 exactly.** On the Fourier modes k=1,…,n−1, the eigenvalues of its signed adjacency are i(cos(πk/n)−(−1)^k)/sin(πk/n), by the finite sine sum. Thus squared magnitudes come in pairs, indexed by cot²((2j−1)π/(2n)), j=1,…,(n−1)/2. These are the roots of the monic polynomial with alternating coefficients binom(n,2s): expand the real part of (sqrt(t)+i)^n divided by sqrt(t). Newton's first three identities give, writing b_j=binom(n,2j),
```
sum t_i    = 2 b1
sum t_i²   = 2 (b1²−2b2)
sum t_i³   = 2 (b1³−3b1 b2+3b3).
```
Substitution gives L=n(n²−1)(n−3)/3 and θ as claimed. Now θ−3n+11=(2n²−19n+50)/5>0, since its discriminant is −39. Hence the carousel lies strictly above D while the triangle-reversed tournament lies below it for this same law.

As checks on order seven, the pairs (L,θ) are (192,7) for the triangle reversal and (448,13) for the carousel, versus target θ=10. The check uses exact skew powers, not near-half asymptotics. This construction isolates a general choice: cancel a dominant symmetric observer by mixing two exchangeable budgets, then compare competitors using the next invariant rather than the sign of the dominant one.
