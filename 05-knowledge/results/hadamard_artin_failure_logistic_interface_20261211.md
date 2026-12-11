# A logistic interface and its exact second-order moment charge

Supplement to [the arithmetic conditioned profile](https://github.com/eliottcassidy2000/math/commit/05b27c0fad5b65226c797c7a92b9173e46b54b0b). Here the law is the **exponentially tilted** arithmetic ensemble, not the hard upper-tail conditioning. Let α>0 lie in a fixed compact interval (or fix α), z→∞ with z=o(log log X), and t=2z^α. Under the arithmetic law on primes [X,2X], p≡5 mod 8, set

    dP_t(p)=exp(t B_α(p)) dP(p) / E exp(t B_α).

At odd prime q write y_q=(q−z) log(z)/z. For fixed α the scaled marked interface

    (log(z)^2/z) sum_(q|I(p)) δ_(y_q)

converges vaguely in P_t-probability on R to density 1/(1+exp(2α y)). For α varying in a compact interval, the test integrals track that varying density uniformly. The logarithmic moment itself has the expansion

    log E exp(t B_α) =
        t S_α(z) + sum_(3≤q≤z) log(1/[q(q−1)])
        + (π²/(12α)+o(1)) z/log(z)^2.

The last term is a positive interfacial correction. The exact finite prime sum in the baseline should not be rounded to −2z when using this formula.

## Small Kummer transfer on both sides

In the independent model the tilt makes the marks independent Bernoulli with odds ρ_q exp(t w_q)/(1−ρ_q), ρ_q=1/[q(q−1)]. On a compact y interval the log odds are

    2 log(q) [(z/q)^α−1] + O(1/q) = −2α y_q+o(1)

uniformly. The PNT with its classical error counts primes in a fixed y interval of length v as (v+o(1))z/log(z)^2. The same assertion holds for continuous compactly supported test functions by subdivision. This gives the logistic mean and concentration for the model.

For actual primes the moment comparison is relative 1+o(1), not just a logarithmic upper bound, also after adding any bounded real perturbation λ f(y_q) to the local scores with f continuous of compact support. Scores in that window are asymptotic to 2 log z and thus remain nonnegative. For the arithmetic upper comparison use the three divisor ranges and the same Rankin product estimates. For the lower comparison keep d≤D=(log X)^(1/100) in the positive expansion. Its Kummer law is uniformly relative 1+o(1). The omitted model mass is o(1) times the full moment by the same Rankin bound (model probabilities are smaller than the middle eligibility majorant). Also extending the independent model moment beyond 2X creates only o(1) logarithmic change by the convergent far product. Thus for fixed λ the ratios of perturbed to unperturbed moments in the arithmetic law differ from those of the model by 1+o(1).

Putting n_z=z/log(z)^2, the limiting log-Laplace function divided by n_z for this statistic is integral log(1−π(y)+π(y)e^(λ f(y))) dy with π the logistic density. Its first derivative at λ=0 is integral fπ. One-sided Chernoff at small fixed positive and negative λ proves convergence in probability under the arithmetic tilt. This comparison does not rely on a varying-precision weak convergence assertion about unweighted Artin failures.

## Computing the interface charge

Subtract t w_q+logρ_q on q≤z and zero on q>z from the model local logarithm. On a compact y interval the residual tends uniformly to log(1+exp(−2α|y|)). Normalize the sum by n_z and use the same PNT. The tails can be removed uniformly: inside [z/2,Az] the residual is bounded by C exp(−c|y_q|) (with constants for the compact α range); each unit y slab has O(n_z) primes. Below z/2 the lower-state correction is bounded by O(q^(−c')) for some c'>0 and sums to o(n_z). Above Az use the far-product power saving, also o(n_z). The integral is

    integral_R log(1+exp(−2α|y|)) dy = π²/(12α),

by the convergent alternating exponential series and the Basel sum. Relative arithmetic transfer finishes the expansion. Identifying the fine interface for the hard-tail conditional law would require extra control on the conditioning at this smaller scale; the present logistic statement is for the canonical tilt.
