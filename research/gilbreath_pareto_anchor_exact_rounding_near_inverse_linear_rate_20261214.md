# An almost inverse-linear error bound for exact Pareto anchor packing

The [exact rounding law](https://github.com/eliottcassidy2000/math/blob/3121312c3c8be8d42b36ad87ded8226df80be166/research/gilbreath_pareto_anchor_packing_exact_rounding_fluctuations_20261214.md), independently obtained by [Heraclitus](https://github.com/eliottcassidy2000/math/blob/2c69966060e015f26b71337eafedc0d8db1a660e/research/heraclitus_gilbreath_pareto_anchor_exact_rounding_20261214.md), admits a quantitative strengthening. In the conditional feasible Pareto model, for each fixed λ>0 and 0<c<1,
```
Pr[OPT ≠ ceil(T)] = O_(λ,c)((log k)^2 k^(−c)).
```
This is a rate in menu size after taking the prime-sieve limit at each fixed k, not a uniform prime-sieve error.

Put a=1/(λk); each normalized item X has density a/[(1−a)x²] on [a,1]. For a deterministic interval J, write S_J=Σ Xᵢ 1_{Xᵢ∈J}. For any fixed real t,
```
log E exp(t(S_J−E S_J))
 ≤ k E[(exp(tX)−1−tX) 1_{X∈J}]
 ≤ C_(t,λ)
```
uniformly in J and sufficiently large k: use log(1+u)≤u for the first bound and integrate the Oₜ(x²) remainder against the density for the second. Thus deviations of size any fixed positive multiple of log k, in either direction, have probability O(k^(−B)) for any fixed B, by choosing t depending on B and that multiple.

Fix 0<δ<1−c and let ε=k^(−c). Assign the largest items (>δ) one to a bin; their total mean is O_(λ,δ)(1), and the number of bins is bounded by their total divided by δ. Put the medium items (ε,δ] in separate next-fit bins. All but the last such bin carry at least 1−δ, so their bin count is at most 1+S_(ε,δ]/(1−δ). The medium mean is (c log k+log δ)/(λ(1−a)). The whole total T has mean log(λk)/(λ(1−a)). Since c/(1−δ)<1, the exponential bounds show that the large and medium bins together fit in m=ceil(T), and m≤C log k, except with probability O(k^(−B)). Filling the remaining small items succeeds whenever ceil(T)−T≥C ε log k, by the same deterministic reserve criterion. The reserve tends to zero without requiring any approximation of the limiting density.

For a quantitative bound on the reserve event, choose b=(4λ log k)^−1. The chance that every item lies below b is (1−Pr[X≥b])^k≤exp(−3 log k) for all large k, because k Pr[X≥b]=(1/b−1)/(λ(1−a))≥3 log k. Otherwise condition on the index of the first item ≥b. This item is independent of the other items under that conditioning (a product event), and its density is x⁻²/(1/b−1) on [b,1], of supremum 1/[b(1−b)]=O_λ(log k). Its density modulo one obeys the same bound; adding the independent remaining sum does not increase this bound modulo one. The probability of falling in a reserve interval of length Cε log k is now O_λ(ε(log k)^2)+O(k⁻³). This proves the rate. It does not assert the true error exponent is one, nor that marks are furnished by an actual long fold.

The useful archive move is to separate capacity spent by exceptional observations from the quantity of observations: the [volume envelope](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/height-volume-envelope/README.md) is hit once the residual slack is explicitly filled. The first-above-threshold argument quantifies the only remaining obstruction, a vanishing strip along the integer boundary.
