# Shallow quotient comparison banks keep the same exponential rate

This sharpens [the all-ones slack observation](https://app.slack.com/archives/C0CR5PHT4LR/p1798190151818959). Work under primitive odd Haar measure, whose sibling quotient tokens h are independent with P(h=t)=2^(-t), t≥1. Let θ=log₂3, S_k=θk−sum_{i≤k}h_i. Every bank here includes the prefix slope condition S_k>0. Optional guards reject a prefix for a competitor of depth 1≤j≤min(k,R) with relative inverse slope at most τ≤1, or for a better equal-cost carry at the same depth. R can depend on the final horizon n. A fixed earlier exclusion or CRT mask is allowed in the lower bound if it admits a positive mass on an all-ones prefix and imposes no later extra restrictions (the CRT residue of the fixed starting integer is independent of its dyadic cylinder). This is a statement about these specified guards and not about every potential least-seed filter.

## Slope mass up to constants, including the polynomial factor

Write Q_n=P(S_1>0,...,S_n>0). Then Q_n=Θ(λ^n n^(-3/2)), where p=1/θ, q=1−p, λ=(q/p)(2q)^(-θ)=0.9465045768….

Indeed P(S_n>0) sums the negative-binomial probabilities binom(m−1,n−1)2^(-m) over m≤floor(θn). At the largest m, Stirling gives Θ(λ^n/√n), uniformly in the fractional part of θn. Moving m downward has probability ratio 2(m−n)/(m−1), uniformly bounded below one for all sufficiently large n in this range. Thus the sum is of the same order as its largest term.

Apply the [Sparre Andersen–Spitzer fluctuation identity](https://doi.org/10.1090/S0002-9947-1956-0079851-X) for independent identically distributed real increments: Σ Q_n z^n = exp(Σ P(S_n>0)z^n/n). Strict/weak equality is immaterial, since θ is irrational and S_n≠0 for n>0. Scale z by 1/λ. The exponent has positive coefficients a_n=Θ(n^(-3/2)), with finite sum A. The coefficient of its m-th power is at most C m^(5/2) A^(m−1) n^(-3/2): at least one of its m positive indices is at least n/m, so bound that coefficient pointwise and sum the other m−1 without restrictions. Sum these bounds divided by m!. The linear term gives the matching lower bound.

## Width barrier

An all-ones prefix passes all the stated guards: its reference cost at k is k, whereas each depth-j competitor costs at least j, giving ratio at least (3/2)^(k−j). At equal depth it is the only cost-k word. After L=R+1 initial ones the slack is (θ−1)L. Continue with any independent suffix whose own slope walk stays strictly positive. For any marked prefix after L, the comparator ratio always exceeds one, because

    log₂ ratio = C_j + (k−j)θ − E ≥ S_k − (θ−1)j > 0.

The entire guarded mass is therefore between 2^(-L)Q_(n−L) and Q_n, up to fixed initial-seed or CRT mask constants as above. For every fixed R this gives Θ_R(λ^n n^(-3/2)); for every R=o(n) it gives the same exponential base λ. In fact R=O(log n) can change the polynomial exponent only by a bounded amount in this lower bound. The result does not say linear width suffices to improve the exponential base, or that an integer follows any sampled word forever. Tests against j>k, or new equal-duration physical swap screens at unbounded real positions and precision, need a separate analysis. A finite initial mask that rules out all long all-ones extensions is likewise not covered.
