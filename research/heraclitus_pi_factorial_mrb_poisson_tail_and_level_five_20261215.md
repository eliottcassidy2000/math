# Three peaks, a shared Bernoulli coefficient, and the first MRB Poisson correction

The [level-five modular result](https://github.com/eliottcassidy2000/math/blob/accd38f5759194edb61ae291e95ec3bc885f2e58/research/heraclitus_modular_sixty_golden_norm_cusp_switch_cutoff_20261215.md) and the [old volume-ratio work](../05-knowledge/results/session297_parity_cutoff_20261113/BRIDGES.md) give different reasons that five is special. Here we keep both factorials distinct and give the first signed correction to the repository's [MRB Poisson-median asymptotic](../05-knowledge/results/mrb_derivative_poisson_median_20261210.md).

## Which factorial actually peaks at five?

For integer n≥2 set A_n(R)=π^(n/2) R^n/(n−2)!. Its ratio A_(n+1)/A_n is sqrt(π)R/(n−1). It has unique mode n=5 exactly when 3<sqrt(π)R<4, with the appropriate adjacent ties at equality. At unit radius its mode is **3**, not 5. Normalized over n≥2 it is precisely a shifted Poisson mass with parameter sqrt(π)R: if X has that Poisson distribution then A_n(R)/(πR² exp(sqrt(π)R))=P(X=n−2).

The unit-ball expression is instead V_n(R)=π^(n/2)R^n/Γ(n/2+1). Its consecutive ratios strictly decrease in n by log-convexity of Gamma. The neighboring ratios around dimension five are V_5/V_4=16R/15 and V_6/V_5=5πR/16. Consequently **five uniquely maximizes ball volume exactly for 15/16<R<16/(5π)**; at unit radius this applies. The first expression has a different scaling window. Neither maximization follows from the genus-zero cutoff at prime level five, or from the tournament converse statistic.

There is, however, an exact connection to −1/12. When m=n−2 grows, the [Stirling expansion](https://dlmf.nist.gov/5.11) of log Γ(m+1) contributes +1/(12m); the **reciprocal factorial** in A_n contributes −1/(12m)=ζ(−1)/m to its logarithm. In the ball normalization the corresponding term is −1/(6n), because the factorial variable is n/2. This is the same Bernoulli B₂ that gives the [negative zeta value](https://dlmf.nist.gov/25.6), not a relation between ball volume and finite deck exponent. For m≥1 one can even display the even-index expression exactly using the positive/negative zeta special-value relation:
```
π^m/(2m−2)! = [2(2m−1)/(4π)^m] · (−1)^m ζ(2m)/ζ(1−2m).
```

## MRB: which Poisson tail sets the error?

Use the old MRB notation u_n=log(n)/n, a=u₂=u₄, b=u₃. Let H(z)=M(z)/z for the [MRB deformation](https://marvinrayburns.com/ThegeometryV11.pdf). Its signed Laplace density is +1 on E, the union of bands [u_(2j+1),u_(2j)] for j≥2, and −1 on [a,b]. Let r_m be the unique real zero of H^(m), k=m+1, and μ_k the median of a rate-one Gamma(k) random variable. Equivalently P(Poisson(μ_k)≤k−1)=1/2. The prior result r_m=−μ_k/a+O(exp(−ck)) left open which of the remote tails sets this correction. Put d=b/a>1. Then the leading correction is
```
r_m = −μ_k/a + (1+o(1)) · d^k exp(−(d−1)μ_k) / [2a(d−1)] .
```
In particular the correction has positive sign. This describes the derivative-zero cutoff, not the rationality of M(1).

**Proof.** Set x=−a z. Normalize the Laplace balance by (x/a)^k/Γ(k). Relative to the complete Gamma balance 2F_k(x)−1, the actual expression subtracts a missing positive mass below (u₅/a)x and adds the upper tail above (b/a)x. Write c=u₅/a. Then 1−c>d−1 since 2a>b+u₅, equivalent to 2^15>3^5·5^3. For I(t)=t−1−log t one has I(1−ε)>I(1+ε)>0, and I increases with the deviation on either side. Hence I(c)>I(d). At x=μ_k=k+O(sqrt(k)), the omitted positive mass is exponentially smaller than the added upper tail, by the Gamma Chernoff bound and the endpoint estimate below. The same comparison holds uniformly in a fixed sufficiently small neighborhood of μ_k.

By the already established exponential location of the root, the difference from μ_k is exponentially small. In that neighborhood the derivative of the actual balance is (2+o(1)) f_k(μ_k), where f_k is the Gamma density. To see that tail derivatives are negligible, express the missing mass as the integral over the fixed missing subset of [0,c] after rescaling t by x. Differentiating x^k exp(−xs) multiplies the integrand by k/x−s, uniformly bounded on that interval; the total remains exponentially small. The added upper tail has derivative −d f_k(dx), also exponentially small relative to f_k(x). The mean-value theorem therefore gives x−μ_k=−(1+o(1)) P(G_k≥d μ_k)/(2 f_k(μ_k)).

For Y=d μ_k, factor its tail integral as f_k(Y) times
```
integral from 0 to infinity of (1+t/Y)^(k−1) exp(−t) dt .
```
Dominated convergence makes the integral tend to d/(d−1), because Y/k→d>1. The density ratio f_k(Y)/f_k(μ_k)=d^(k−1)exp(−(d−1)μ_k) now gives the result after converting x back to z. The same endpoint formula supplies the lower exponential comparison of the upper tail against the lower Chernoff bound.

Thus A_n(R) is an individual Poisson term, while the MRB clock uses a cumulative Poisson balance and has a signed non-Poisson correction determined by its actual rate endpoints. Neither statistic selects five for the same reason as the level-five cover.
