# Exact Pareto anchor rounding fails with probability at most O(log k / k)

[Hardy's many-mark limit](https://github.com/eliottcassidy2000/math/blob/704ab52e3611c46bdfd2ca5c5a75d9e50e026335/research/hardy_gilbreath_anchor_packing_many_mark_pareto_limit_20261214.md) gives the first-order count. [Heraclitus's exact rounding theorem](https://github.com/eliottcassidy2000/math/blob/2c69966060e015f26b71337eafedc0d8db1a660e/research/heraclitus_gilbreath_pareto_anchor_exact_rounding_20261214.md) identifies the integer optimum and fluctuation law with probability tending to one. Here is a quantitative extension in the **same iterated model**.

Fix λ>0. Take the prime-sieve limit at each fixed k, giving independent Pareto(1) normalized least-factor logs. Condition on their maximum being below λk; divide by λk so the capacity is 1. The conditional sizes U_i are independent with density
     
    f_k(u) = u^(-2)/(λk−1),  1/(λk) ≤ u ≤ 1.

Let S=ΣU_i, and let B be the number of bins opened by first-fit decreasing. Then

    Pr(B ≠ ceil S | feasible) = O_λ(log k / k).

The optimum is between ceil S and B, so it satisfies the same error bound. More specifically the last new bin is opened by an item of size O_λ(1/k), except on an event of probability O_λ(k^(-3)). The rate is conditional in the Pareto model, **not** a uniform sieve error over growing prime masks.

## 1. Locate the last opening using small mass, not the two large totals

Put m=log k. Direct integration gives ES=m/λ+O_λ(1) and Σ EU_i²=O_λ(1). For independent variables bounded by 1 with bounded total variance, the exponential moment estimate E exp(s Σ(Y_i−EY_i))≤exp(V(e^s−1−s)) applies to both signs, with V a bound on total variance. It follows by bounding the exponential Taylor remainder on [−1,1] by (e^s−1−s)y² for s>0, then multiplying the independent expectations. Choosing s of order log m shows that

    m/(2λ) ≤ S ≤ 2m/λ

except with probability O_λ(k^(-4)) for sufficiently large k.

Choose a sufficiently large fixed d, and set δ=d/m. The number of items above δ has mean O(m/(λd)). A binomial Chernoff bound makes the probability of more than m/(3λ) such items O_λ(k^(-4)): for mean μ and threshold n, the bound (eμ/n)^n suffices and d can be chosen to make its exponent as large as needed. On the complement, an item larger than δ cannot open the last bin. All bins would have opened on this small set, whereas B≥S.

Now choose a fixed C so large that log(λ C)/λ > 2+2d/λ. Let L=Σ U_i 1_(U_i<C/k). Its mean tends to log(λ C)/λ by integration; its summands lie in [0,C/k], so the usual bounded-difference or elementary exponential-moment bound gives probability exp(−c_λ k) of L≤1+2d/λ.

If the last opening item t satisfies C/k≤t≤δ, then none of the items of L has been processed at that opening. All B−1 earlier bins already have load at least 1−t, or else first-fit would not open a bin. Hence S−L≥(B−1)(1−t)≥(S−1)(1−δ), implying L≤1+δ S≤1+2d/λ. This contradicts the small-mass lower bound. Thus t<C/k with the polynomially small exception asserted.

For such t, S≥(B−1)(1−t), so B=O_λ(m) and B−1−S=O_λ(m/k) as an upper bound. The only remaining failure of exact rounding is S lying within O_λ(m/k) just below an integer.

## 2. Uniform anti-concentration modulo one

We prove a bounded density for S mod 1 uniformly in k, rather than relying only on an atom-free weak limit. Put ψ_k(t)=E exp(it U_1), and introduce an independent copy U'_1.

* For 2≤|t|≤λk/8, the event U_1 in [1/|t|,2/|t|] and U'_1≤1/(4|t|) has probability ≫_λ |t|/k by the density. On it |t|(U_1−U'_1) lies in [3/4,2], where 1−cos is bounded below. Since 1−|ψ_k(t)|²=E[1−cos(t(U_1−U'_1))], we obtain |ψ_k(t)|^k≤exp(−c_λ |t|).
* For |t|≥λk/8, the unscaled variable λk U_1 is Pareto(1) conditioned to ≤λk. It differs in total variation from the unconditioned law by 1/(λk). The unconditioned characteristic function has modulus strictly below 1 at each nonzero argument (the law has a density) and tends to zero at infinity, for example by integration by parts. It thus has a uniform modulus bound ρ<1 on |t/(λk)|≥1/8. This bounds |ψ_k(t)|^k exponentially for λk/8≤|t|≤Rk for fixed R.
* Integration by parts for f_k, whose endpoint and total variation bounds are O_λ(k), gives |ψ_k(t)|≤C_λ k/|t|. Choose R>2C_λ to sum the k-th powers of this bound at all |t|>Rk on the 2π lattice, obtaining O_λ(k 2^(-k)).

These three ranges give a bounded absolute sum of the Fourier coefficients ψ_k(2πj)^k of S mod 1. The Fourier series represents a density (finite measures on the circle are determined by their Fourier coefficients), with a uniform supremum bound. Thus an interval of width O_λ(m/k) below the next integer has probability O_λ(m/k). Combine with step 1.

As a result, once the Pareto limit is taken, the error introduced by replacing the anchor-packing distribution with the rounded aggregate distribution is O_λ(log k/k) in total variation, by coupling them on the same samples. At the prime level this pertains to furnished fixed menus before k grows. Nothing here estimates least factors at fold-selected addresses or proves Gilbreath.

### Expected overhead

On the high-probability event of step 1, B−1−S=O_λ(log k/k)<1 and hence B−ceil S≤1. Outside that event the difference is at most k, and the exceptional probability is O_λ(k^(-3)). Therefore E[B−ceil S]=O_λ(log k/k), also bounding the mean overhead of optimal packing. This quantifies the packing remainder when transferring [Hadamard's mean phase law](https://github.com/eliottcassidy2000/math/blob/fcaecbe41eb6b58b8f038cfec1b68f48137d7b0d/research/gilbreath_many_anchor_pareto_mean_phase_oscillation_20261214.md) from the rounded log mass to the actual bin count. It does not assert a corresponding rate for the separate convergence of the centered log-mass distribution.
