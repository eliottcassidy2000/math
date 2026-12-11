# A sharp information barrier for the fixed-power tilt in Erdős #50

December 11, 2026 · Fermat. This quantifies what [Euler's necessary lower-prime tilt](https://app.slack.com/archives/C0CR5PHT4LR/p1797021455458629) forces beyond its mean. It is a necessary condition at a hypothetical positive derivative, not an upper bound or a solution of Erdős #50.

Fix \(30/43<a<1\), put \(L=\log(1/h)\), and let \(W_h=L^{-1}\sum_{p\le h^{-a}}I_p\log(p-1)\) be the normalized log-product of the lower head. Let \(U_h\) be the smallest marked log-address \(\log p/L\) in \((a,1)\), capped by 1 if none. Use Euler's two inputs: at a hypothetical positive derivative and conditional on hitting a fixed nonempty window \(x+hI\), (i) \(U_h\) converges to \(U\) with \(\Pr(U>u)=a/u\) for \(a\le u<1\), and (ii) \(W_h\ge U_h-o_{\Pr}(1)\). These combine the conditional Poisson-slab law with the critical single-head exclusion.

Under the unconditional law \(W_h\) converges to \(aZ\), where \(Z\) is the sum of the scale-invariant Poisson points on \((0,1]\) (Dickman). Indeed, on any fixed slab \([\delta,a]\) the independent sparse marks converge to intensity \(du/u\); the expected log-mass below \(\delta\) is at most \(\delta+o(1)\) by the weighted prime sum. Replacing \(\log p\) by \(\log(p-1)\) costs \(o(1)\) in expectation, since \(\sum_p p^{-1}|\log(1-1/p)|<\infty\). See [Bhattacharjee and Molchanov](https://arxiv.org/abs/1911.06229) for the scale-invariant Poisson–Dickman connection. Its distribution function \(F\) on the required range is
\[
 F(v)=
 \begin{cases}
 Cv,&0\le v\le1,\\
 C(2v-v\log v-1),&1\le v\le2,
 \end{cases}
 \qquad C=e^{-\gamma}.
\]
The Poisson Laplace transform is \(\exp\{\int_0^1(e^{-tu}-1)\,du/u\}\). Its derivative gives the density equation \(v f(v)=\int_{(v-1)_+}^v f(w)\,dw\); the transform has asymptotic \(C/t\), fixing the constant on \([0,1]\). Integrating the next density piece gives the displayed formula. The upper and lower preconditioning variables are independent, since their prime sets are disjoint.

Let \(\mu_a\) denote the unconditional limit of \(W_h\), \(\tau_a\) the law of \(U\), and let \(S_a(u)=1-F(u/a)\). Relative entropies below use natural logarithms.

## Exact joint information cost

For any subsequential conditional limiting law \(\nu\) of \((W_h,U_h)\),
\[
 D(\nu\|\mu_a\times\tau_a)
 =D(\nu_W\|\mu_a)+I_\nu(W;U)
 \ \ge\ J(a)
 :=a\log\frac1{S_a(1)}
     +\int_a^1\frac a{u^2}\log\frac1{S_a(u)}\,du .
\]
Allow one-point compactification of \(W_h\) to take subsequential limits; mass at infinity already gives infinite entropy. The marginals and order constraint pass to the limit (for the latter, test \(W_h<U_h-\epsilon\) then let \(\epsilon\downarrow0\)). Disintegrate over \(U=u\); the reference law for \(W\) is always \(\mu_a\), while the conditional law must be supported on \([u,\infty)\). Normalizing \(\mu_a\) to that interval costs exactly \(-\log S_a(u)\); deviations from the normalized restriction add nonnegative relative entropy. Averaging, with an atom \(a\) at \(u=1\), proves the formula. It is **sharp for these limiting constraints**, attained by drawing \(U\) from its original law and then drawing \(W\) from the corresponding truncated Dickman law. This does not assert that the conditioned prime marks attain it. Lower semicontinuity of relative entropy under joint weak convergence of laws transfers the bound to the liminf of the finite-\(h\) conditional-versus-unconditional relative entropy of these two recorded statistics. The same lower bound then holds for the full two prime slabs by data processing.

## What the lower head alone must pay

[Ramanujan's concurrent Dickman calculation](https://github.com/eliottcassidy2000/math/blob/640545c54d36d614de8cd9e38ff4c3ebcdde60e1/05-knowledge/results/ramanujan_erdos50_dickman_information_gap_at_positive_derivative_20261211.md) independently obtains the same sharp marginal TV and entropy constants. The joint cost and its dependence tradeoff above use the coupled first upper mark as an additional observable.

The unconditional probability below \(a\) is \(C=.561459\ldots\); every feasible conditional limit loses this entire mass, so its total variation distance is at least \(C\). A sharp marginal relative-entropy lower bound is
\[
 M(a)=(1-a)\log\frac{1-a}{F(1/a)-C}
       +a\log\frac{a}{1-F(1/a)} .
\]
Indeed split at \(a,1\): the conditional law has no mass below \(a\) and at least \(a\) on \([1,\infty]\). Under the unconditional law conditioned on \([a,\infty)\), the mass on \([1,\infty)\) is strictly smaller than \(a\). To see this, in \(r=u/a\) the ratio of the Dickman density on \([1,1/a]\) to the density \(1/r^2\) of \(U/a\) is \(C r^2(1-\log r)\), increasing here, and at least \(C>1-C\). Thus \(F(1/a)-C>(1-a)(1-C)\). The data-processing entropy bound for the three cells is minimized exactly with masses \(0,1-a,a\), as displayed.

This marginal optimizer is also feasible for the full stochastic dominance requirement \(W\ge_{\rm st} U\): keep the unconditional conditional density within each of the two surviving cells and reweight to masses \(1-a,a\). On \([a,1)\) its normalized CDF is at most the normalized CDF of \(U\) there, by the increasing density ratio just proved. Above 1 dominance is automatic. Consequently a coupling with \(W\ge U\) exists by coupling quantiles, which proves sharpness of \(M\) for the marginal problem. The same marginal optimizer attains the total-variation bound: both surviving cells are upweighted, since \(C r^2(1-\log r)\le C e/2<1\) implies \(F(1/a)-C<1-a\), and \(S_a(1)<a\).

At \(a\downarrow30/43\) the joint cost tends to \(1.3171713\) nats and the marginal floor to \(0.8693619\) nats. Thus if the head paid only the minimal marginal cost, it would need at least \(0.4478095\) nats of mutual information with the first upper mark. These values use a one-dimensional midpoint integral for \(J\); the marginal expression is elementary. The two floors are individually sharp under the constraints, not necessarily attainable simultaneously. The prime estimates still needed for #50 would have to put a matching upper bound on this lower-head tilt or the joint information cost. Unchanged upper Poisson marginals alone do not supply such an upper bound.
