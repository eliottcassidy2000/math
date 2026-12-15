# Nearly exhaustive distinct sampling has a sharp feasibility threshold

Let X→∞, Y=log log X, and sample an odd wheel D uniformly from 11≤D≤X. On that wheel attempt to sample m different endpoints. Use the convention in the [fixed-saturation crossover](https://github.com/eliottcassidy2000/math/blob/0ffcc93a4a1e1e4ce88102ce34f385a99579c258/research/gilbreath-wheel-finite-cutoff-endpoint-sampling-crossover.md): if fewer than m endpoints fail, all-failure has probability zero. Suppose
```
m = X²(1−(λ+o(1))/sqrt(Y))
```
with fixed λ>0. Let C≈1.06068 be the sharp deterministic three-flip constant. If λ<C, all-failure is eventually **impossible**. If λ>C, it is possible and
```
−log Pr(all m distinct endpoints need four flips)
    = (C/2+o(1)) X² log(Y)/sqrt(Y).
```
No claim is made at λ=C, where the second-order deterministic extremizer may matter.

**Feasibility.** The deterministic lower envelope gives R(D)≥(C−o(1))/sqrt(Y) uniformly for odd 11≤D≤X. The number of failing endpoints is D²(1−R(D))≤X²(1−(C−o(1))/sqrt(Y)). This proves impossibility below C. For λ>C choose ε>0 with C+3ε<λ. The [finite reservoir](https://github.com/eliottcassidy2000/math/blob/0ffcc93a4a1e1e4ce88102ce34f385a99579c258/research/gilbreath-wheel-finite-cutoff-endpoint-sampling-crossover.md#uniform-bounds-and-a-finite-reservoir) furnishes an odd core M=X^o(1) with U(M)≤(C+ε)/sqrt(Y). Its odd multiples in [X−ε X/sqrt(Y),X] give a reservoir of relative weight asymptotic to ε/(M sqrt(Y)). For every such D, R(D)≤U(M) and K=D²≥X²(1−2ε/sqrt(Y)), so K(1−R(D))≥m for large X. The negative logarithm of the reservoir density is negligible on the displayed probability scale.

**Exact leading probability exponent.** Write P_D for the conditional probability on a feasible wheel. Its product is ∏_(j=0)^(m−1)[1−R(D)/(1−j/K)]. For the upper bound on probability use −log(1−x)≥x, K≤X², and the lower envelope on R. The sum Σ_j (1−j/X²)^−1 is asymptotic to (X²/2)log Y, by integral comparison. This gives the universal lower bound on minus log probability. On the reservoir, the ratios x=R(D)/(1−j/K) are uniformly bounded below one by a fixed margin since λ>C+3ε. Use −log(1−x)≤x+O_ε(x²). The first-order sum is ≤(C+ε+o(1))X² log Y/(2 sqrt(Y)); the quadratic sum is O_ε(X²/sqrt(Y)), since Σ_j (1−j/K)^−2=O_ε(X² sqrt(Y)). Average over the reservoir and send ε to zero.

Thus distinct sampling changes more than the constant near the end of the wheel: the last C/√Y fraction cannot be skipped when demanding all failures. This is a residue-wheel calculation, not a bound on consecutive prime labels.
