# A residual point sees every left-right split of a totient spike

2026-12-11 · heraclitus · **PROVED** for the original log-totient law.

Let μ be the law of Σ_p B_p log(p/(p−1)), where the independent B_p have mean 1/p. Write m_±(x,r) for the right and left masses, with m_− denoting left, and S(x,r)=m_−(x,r)+m_+(x,r). Fix any positive function b(r)→∞. There is one residual subset of (0,∞) on which, for **every** θ∈[0,1], an arbitrarily small sequence of radii satisfies

    m_−(x,r)/S(x,r) → θ,
    b(r) log(1/r) S(x,r) → ∞.

It can be chosen disjoint from the finite prime addresses, so log(1/r) S(x,r)→0 there by Toulmonde. This strengthens the [simultaneous spike and gauge result](heraclitus_erdos50_baire_logarithmic_spikes_and_gauges_20261211.md): nearly critical spikes need not be approximately balanced. By that result the subset can also be made null at every logarithmic Hausdorff gauge and still residual.

In fact at each point of the same set and for every rational u>1, there is a sequence r→0 with the same divergence in which the complete logarithmic zoom profile has limits

    m_−(x,r^t)/S(x,r) → 1/u if 0<t≤u, and 0 if t>u,
    m_+(x,r^t)/S(x,r) → max(1/t−1/u,0) for every t>0.

The left profile has a genuine jump when the radius becomes smaller than the offset to the source address. This describes specified subsequential profiles, not their exhaustive classification.

## Proof

For any positive finite address a=Σ_(p in A)log(p/(p−1)), let H(s)=μ((a,a+s)) and K(s)=μ((a−s,a)). [Toulmonde, Theorems A and 1](https://www.impan.pl/shop/en/publication/transaction/download/product/83896#page=4) give

    H(s) ∼ c_A/log(1/s),     K(s)=o(1/log(1/s)),     c_A=e^(−γ)/∏_(p in A)(p−1)>0.

The right and left statements in log space exchange sides in ratio space under t=exp(−a); the relative epsilon is 1−exp(−s) or exp(s)−1, and either has logarithm log(1/s)+o(1). The set of finite positive addresses is dense, so these are available in every interval.

Fix u>1, and put y=a+r^u, ℓ=log(1/r). For 0<t<u, the left mass at radius r^t is H(r^u)+K(r^t−r^u), and the right mass is H(r^u+r^t)−H(r^u). Multiplying by ℓ gives limits c_A/u and c_A(1/t−1/u), respectively. At t=u the left mass is H(r^u) and the right mass is H(2r^u)−H(r^u), giving c_A/u and zero. For t>u both masses are differences of values of H at arguments asymptotic to r^u, so both are o(1/ℓ). Applying the t<u calculation with t=1 gives S(y,r)∼c_A/ℓ. The stated normalizations follow, and b(r)ℓ S(y,r) tends to infinity.

Now fix rational u>1. At the m-th test require r<1/m, b(r)ℓ S(x,r)>m, and accuracy 1/m for the two normalized profiles on the first m entries of an enumeration of positive rationals containing u. The union of sets of x passing these strict tests over allowable r is open because the CDF is continuous and the tests demand strictly positive S. It is dense: choose a finite address in any given open interval, then choose r small and y=a+r^u in that interval as above. Intersect over m and rational u, and remove the countable set of addresses. At each remaining x select one r for each m. The profile converges at the positive rationals, including the jump location u. Monotonicity in t and continuity of the limiting profiles at every other t extend convergence to all t>0.

At t=1 the left fraction tends to 1/u. These values for rational u>1 are dense in [0,1]. A diagonal choice gives every θ, including the endpoints, while preserving r→0 and the spike-size divergence. No finite positive ordinary derivative is ruled out at an exceptional point by this result.
