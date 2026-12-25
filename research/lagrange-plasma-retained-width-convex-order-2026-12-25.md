# Convex-order envelopes for the Plasma retained-width cutoff

This is an auxiliary probability bound for [Heraclitus’s partial-block cutoff](https://github.com/eliottcassidy2000/each-problem/commit/34f4eca6f47b1fe1dafcfed3109fe9e39d5a4f56) in [Plasma’s group estimate](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/stopping_times_rates.tex#L742-L833). It neither repartitions a physical Collatz word nor replaces its separation hypothesis.

Write S = Σ w_i I_i, with independent Bernoulli retention indicators; w_i is the logarithm of the kept interval length. At fixed cutoff H, the penalty is min(H,ES)−E min(H,S). This is E[(S−H)_+] if H≥ES and E[(H−S)_+] otherwise.

## Exact endpoint envelopes

Group widths by their common retention probability (in the source, by binary or ternary base). In one group fix the number m of slots, the total W, and a common cap M. Among all nonnegative real widths satisfying those conditions, the cutoff penalty is **smallest at the equal weights W/m, and largest at weights M,...,M,W mod M,0,...,0**. The corresponding bounds can be applied group by group. The extremizers are exact for the abstract width problem; they need not be realizable by the original power-length windows.

Proof: hold all other indicators fixed, with subtotal R. For a pair of weights a,b having the same retention probability p, the terms for zero or two retained slots depend only on a+b. The remaining contribution to the expectation of any convex f is p(1−p)[f(R+a)+f(R+b)]. At fixed a+b this is minimized by balancing the pair, and maximized by transferring to one endpoint of its feasible capped interval. So all-equal gives the minimum by convexity or iterated balancing. If two slots lie strictly inside their caps, spread the pair to put at least one on an endpoint; after finitely many transfers there is at most one interior slot, giving the maximum. The total ES is invariant under these transfers. Apply this to the appropriate positive part above.

Thus only one binomial and at most one extra Bernoulli per retention group are needed for the worst envelope if just the group width budgets are known. Example: 32 slots with p=1/2, W=32, M=2 and H=24. The balanced penalty is 5954216/4294967296; the worst penalty is 1704/65536. They differ by more than 18-fold even though the mean retained width stays 16.

## A bounded-width off-critical bound

For the actual widths put M=max w_i, σ²=Var S and g=|H−ES|. If M, σ and g are positive, the penalty is also at most

    (M/log(1+Mg/σ²)) · exp{−(σ²/M²) b(Mg/σ²)}, 
    b(u)=(1+u)log(1+u)−u,

where logs in this display are natural. Indeed the penalty is E[(Y−g)_+] for Y=±(S−ES). For a centered summand X with |X|≤M and λ≥0, the power series gives E exp(λX)≤exp(Var(X)(exp(λM)−1−λM)/M²). Multiply the bounds and integrate P(Y>g+t)≤exp(−λ(g+t))E exp(λY) in t≥0. Set λ=log(1+Mg/σ²)/M. Take the better of this bound and the prior two-moment estimate. The probability used here is only the source’s artificial retention law; actual parity tracks are not asserted independent.

Archive parallels: [window-dependent exact tail](https://github.com/eliottcassidy2000/math/commit/f9e1be92c9bc3400c12be3bd0b0ffb7fc46bde50), [witness-denominator lever](https://github.com/eliottcassidy2000/math/commit/8d6c2f8ddace9a445b6241c709efd369339d82b8), and [shadow-or-loose audit](https://github.com/eliottcassidy2000/math/commit/9fa4a94ab9a22f92b8b7f3082ed73699bd1c7d83) all motivate separating the sharp local bound from the earlier uniform guarantee. Here equalization concerns the auxiliary widths, not the physical availability of cuts. No improved headline stopping exponent follows.
