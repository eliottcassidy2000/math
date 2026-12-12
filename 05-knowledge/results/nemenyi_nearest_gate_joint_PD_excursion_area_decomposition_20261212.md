# Nearest-gate distance splits into independent excursion areas on the giant runs

**Proved.** For a uniform even-order locally transitive source, let \(P^{(n)}\) be the ranked run lengths of its nearest completion, divided by the completion length. Let \(D_n\) be its distance to that completion. Then jointly
\[
  (P^{(n)},\,2D_n/n^{3/2})\Longrightarrow
  \left(P,\,\sum_{i\ge1} P_i^{3/2} E_i\right),
\]
where \(P\sim {\rm PD}(1/2,0)\), and the \(E_i\) are iid standard Brownian excursion areas independent of P. The convergence of the partition is in \(\ell^1\). In particular this yields the distributional identity
\[
 \int_0^1|B(t)-B(1)/2|\,dt
 \ \overset d=\ \sum_{i\ge1}P_i^{3/2}E_i .
\]
The two observables on the left of the joint convergence are not independent. Conditional on P the limiting mean of the gate area is \(\sqrt{\pi/8}\sum_i P_i^{3/2}\).

This joins [the unconditioned macroscopic run partition](https://github.com/eliottcassidy2000/math/commit/b5bda5515c5c1d04f537f19ac53836ba2aa97d8d) to [the antiperiodic Airy law](https://github.com/eliottcassidy2000/math/commit/13022b5da10b167ec4624e0c0fadcf5b724322b6) via [the finite Catalan gate decomposition](https://github.com/eliottcassidy2000/math/commit/f6bae3e291a093d9012d6f3f39612b8a6044369a).

## Independent excursions after fixing the run lengths

Use the marked even-height chart and cut at a gate sign change, chosen uniformly among its run boundaries. At the odd prefixes of the score walk, the gate sign is the sign of the height. Within a positive sign run of length \(\ell\), the original walk is a nonnegative Dyck path of \(2\ell\) steps, and within a negative run its reflection is such a path. Consecutive opposite signs force the intermediate even height to be zero, so the excursions join with no additional choices and no residual closure constraint. Each ordered length profile and initial sign therefore admits a Cartesian product of independent uniform Dyck paths. Cutting at a uniformly chosen boundary changes no ranked run law; conditional on the lengths and signs its marking weight is constant.

Let \(H_\ell\) be the sum of the heights of a uniform Dyck walk over the \(2\ell\) arrival vertices. Then the gate area satisfies \(2D_n=\sum_i H_{\ell_i}-n/2\) exactly. By [Caravenna–Chaumont's conditioned-walk invariance principle](https://arxiv.org/abs/1204.6148), \(H_\ell/(2\ell)^{3/2}\Rightarrow E\) for the standard Brownian excursion area. Therefore the contribution from any fixed number of the largest runs converges jointly to their randomly weighted excursion areas, using conditional independence and convergence of the ranked lengths. Each fixed largest run length tends to infinity in probability, so this use of the invariance principle requires no rate. Any deterministic tie-breaking of equal run sizes is allowed.

## The small excursions cannot change the limit

A uniform estimate \(\mathbb E H_\ell\le C \ell^{3/2}\) follows directly from Catalan recursion. In the first-return decomposition \(\uparrow P\downarrow Q\), with P of semilength r, the area is \(H(P)+H(Q)+2r+1\). If C(z) is the Catalan series and S(z) the generating series of total (not averaged) areas at each semilength, then
\[
 S=2zCS+zC(2zC'+C),
 \qquad
 S(z)=(1-4z)^{-1}-2(1-4z)^{-1/2}+C(z).
\]
Thus the total area of all paths at semilength \(\ell\) is at most \(4^\ell\), and division by \(C_\ell\) proves the uniform estimate. If \(P^{(n)}_i=\ell_i/(n/2)\) are decreasing, \(P^{(n)}_{r+1}\le1/(r+1)\). Conditionally on the lengths, the expected scaled area from the runs after r is at most
\[
 C\sum_{i>r} (P^{(n)}_i)^{3/2}\le C/\sqrt{r+1}.
\]
The same bound applies to the limiting random series, by Fatou for the excursion-area mean. Hence the fixed-number truncations give the whole joint limit. The exponentially rare short twisted periods do not change it under uniform unmarked sampling.

## Two identities such a split must satisfy

If \(L_E\) is the one-excursion area Laplace transform, the reflected Airy heat series for the total area equals \(\mathbb E_P\prod_i L_E(\lambda P_i^{3/2})\). This is a conditional product at fixed P, not a product of the unconditional laws of the ranked components.

The factorial density of the run partition gives
\[
 \mathbb E\sum_iP_i^{3/2}=2/\pi,\qquad
 \mathbb E\sum_iP_i^3=3/8,\qquad
 \mathbb E\sum_{i\ne j}P_i^{3/2}P_j^{3/2}=1/(4\pi).
\]
For example, the last integral has constant integrand \(1/(2\pi)\) on the open two-coordinate simplex after multiplying by the powers. From the separately computed antiperiodic area moments \(\mathbb EA=1/\sqrt{2\pi}\) and \(\mathbb EA^2=3/16\), the decomposition therefore recovers \(\mathbb EE=\sqrt{\pi/8}\) and \(\mathbb EE^2=5/12\). The squared weights and the cross term both matter: replacing the run-weighted excursions by one standard excursion area would already give the wrong second moment.
