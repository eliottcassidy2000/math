# Erdős #50: uniform thin-parent transition from two logarithms to one

**Proved.** This extends [Euler's fixed-relative-width parent budget](https://app.slack.com/archives/C0CR5PHT4LR/p1796964302524219) to parents arbitrarily near the upper boundary, including power-separated and superpolynomial separations. It uses the [marked entrance weight](kaczynski_erdos50_first_entrance_weights_and_five_prime_pareto_20261211.md).

Fix a target interval [a,b] of width H=b−a→0, bounded away from zero. Let a particular selected finite parent have value x=b+g, 0<g≤H, last selected prime p0, and A=∏_(q in parent)(q−1). Set

    Q=x/H, L=log Q, V=max(p0,x/(g+H)), U=x/g.

The *unconditional* probability mass of realizations whose terminal value lies in [a,b] and whose first entrance is exactly one selected prime after this parent is

    e^(−γ)/A · max(0, 1/log V − 1/log U) + O(1/(A L³)).     (1)

The error is absolute but uniform in g, p0 and the parent, and U can be arbitrarily large. The mass includes the cost of realizing the parent, not just the conditional continuation given its selection pattern.

If p0≤x/(g+H) and log(H/g)→∞, (1) gives the equivalent

    e^(−γ)/A · log(H/g) / [ L (L+log(H/g)) ].

For g=H^(α+o(1)) and fixed α>1, it is asymptotic to e^(−γ)(1−1/α)/(A L). For g comparable to H, the exact leading local kernel in (1) is e^(−γ)log((g+H)/g)/(A L²) with that same p0 constraint. For the 3/4 problem, 1/A=4(x−3/4)/(xD), with D the parent's signed numerator defect, so an upper-edge boundary layer can carry one fewer logarithmic penalty than the fixed-overshoot band. Any aggregate bound must account for these parent layers.

## Proof

The allowed next prime q lies between L0=x/(g+H) and U=x/g and must exceed p0; all earlier parent values exceeded b because the product decreases. The arrival value is x'=x(1−1/q), whose lower-edge vacancy mark is R'=x'/(x'−a), and the full vacant cutoff is T=max(q,R'). At x'=a the survival mass is zero (altering this endpoint convention makes an exponentially small change to the estimate). Each permitted q contributes

    (1/[A(q−1)]) · ∏_(r≤T prime)(1−1/r) · (1 − loss).

The tail Markov estimate in the entrance lemma gives 0≤loss≪R'/(T log T). If q≥4Q then x'−a=g+H−x/q≥3H/4, so R'≤4Q/3, T=q, and loss≪Q/(q log q). If q≤4Q then q≥Q/2, T≥q, and loss≪1/L. Summing these losses, using ∑_{Q/2≤q≤4Q}1/q≪1/L and ∑_{q≥4Q}1/q²≪1/(Q L), costs O(1/(A L³)) after the vacancy factor.

From the [quantitative prime number theorem](https://arxiv.org/abs/2204.01980) and the [Mertens-product asymptotic](https://www.numdam.org/articles/10.5802/jtnb.687/), the vacancy product is e^(−γ)/log T · (1+O(log^(-2)T)). Indeed partial summation improves the Mertens-sum remainder to O(log^(-B)T) for any fixed B, and the p^(−2) and higher log terms have rapidly converging tails. The total contribution of the product error is O(1/(A L³)), even summing q to infinity. Replacing q−1 by q is smaller.

It remains to replace log T by log q. Only q≤4Q need consideration, and the exact formula gives

    log(T/q) ≤ log^+(L0/(q−L0))  for q>L0.

On 0≤q−L0<Q/L², use the crude bound |1/log T−1/log q|=O(1/L); the reciprocal-prime sum in this sliver is O(L^(−3)) by the quantitative PNT. Outside it, partition into bands q−L0≈Qexp(−j) for j up to O(log L). Their reciprocal-prime masses are O(exp(−j)/L) plus a uniformly exponentially small remainder. Weighting them by O(1+j) gives O(1/L), so the logarithmic replacement costs O(1/(A L³)) as well. Finally partial summation gives uniformly for all U≥V≥Q/2,

    ∑_(V<q<U prime) 1/(q log q) = 1/log V − 1/log U + O(L^(−3)).

Changing inclusion at finite endpoints costs O(1/(Q L)). If U≤V there is no eligible prime apart from harmless coinciding endpoints. This proves (1).

## Archive lenses

* [Harmonic finite-window collisions and the Buchstab edge](harmonic_address_finite_window_collision_buchstab_transition_20261210.md): let precision move with the observable edge rather than freezing the vacancy window.
* [Stable bridge Mellin crossover](stable_closed_path_crossover_bridge_mellin_20261210.md): use the actual two endpoints in the continuum tail integral; its difference survives when either individual term is larger.
* [Product-Gamma hazard-order scout](../../07-reflections/gmc-product-gamma-young-cover-hazard-order-scout-20260802.md): keep the chosen branch in the hazard while changing the threshold. The source is a heuristic analogy only; here the prime hazard is proved directly.
