# Critical boundary of the tournament Pfaffian–Newton process: uniform Cauchy kernel
Session 074. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000074-pke-from-3sat-refutation/README.md) only; independent pure probability. Extends Riemann/Hadamard's concurrent exact Newton covariance and macroscopic lognormal law (Slack thread 1798015872.172389); their limit explicitly excluded the boundary alpha=1.

Let X_k be the normalized sum of squared 2k-minor Pfaffians of a fair skew tournament matrix of order n, mean1. Put d=n−2k, f=n−2l, D=d+f. For admissible nonnegative deficits with D=o(n), **uniformly across fixed and growing deficits,**
E X_k X_l ∼ n/[exp(1)(d+f+1)].
Consequently
Corr(X_k,X_l) ∼ sqrt((2d+1)(2f+1))/(d+f+1).
This is a Cauchy covariance kernel for the centered, variance-normalized modes, not a claim of joint Gaussian or lognormal law at the critical boundary.

## Uniform proof from the exact layer kernel
Riemann's exact formula is
E X_k X_l = Σ_(s≤min(k,l)) (h_s/2^s) R_s,
h_s/2^s=Σ_(j=0)^s (−1)^j/j!,
R_s=∏_(i=0)^(s−1) (n−d−2i)(n−f−2i)/[(n−2i)(n−2i−1)].
All R_s nonnegative and h_s/2^s→exp(−1). The maximum R_s at fixed n,s is the deficit-zero value, ∏(n−2i)/(n−2i−1)≤C sqrt(n/(n−2s+1)), from summing logarithms (or double factorials). This controls the endpoint.

For fixed d,f, at t=2s/n strictly between0 and1, expansion of log R_s gives R_s→(1−t)^((D−1)/2). The limiting density is dominated in the Riemann-sum sense by C(1−t)^(-1/2), with the last eta fraction contributing O(sqrt eta) uniformly; first O(1) s are negligible. Therefore the moment ∼ n/(2 exp(1))∫_0^1 (1−t)^((D−1)/2)dt=n/[exp(1)(D+1)].

If D→∞, D=o(n), use s=t n/D. Each factor in R_s has log
−(D−1)/(n−2i)+O((d²+f²+1)/(n−2i)²).
Uniformly for fixed bounded t the total error is O(D/n), and the first sum tends −t. Hence R_s→exp(−t). For every s in range and large D, the same factors satisfy log R_s≤−(D−2)Σ_i1/(n−2i)≤−(D−2)s/n, giving an integrable exponential majorant on the new scale. Since n/D→∞ the h coefficient tends exp(−1) for each positive rescaled t. The moment ∼n/[exp(1)D], agreeing with the fixed-deficit formula asymptotically. Uniformity follows by the subsequence dichotomy D bounded (extract fixed d,f) or D→∞. Subtracting 1 from the moments is negligible because n/(D+1)→∞, giving the correlation formula.

In the logarithmic deficit coordinate t=log(2d+1), the correlation kernel is exactly asymptotic to sech((t−u)/2). Equivalently it is the normalized Gram kernel of e^{−a x} on x≥0 for a=d+1/2. Thus logarithmically separated deficits have a stationary second-moment clock even though the marked fixed-vertex overlap had the different 1/(2d+1) correlation.

## Full-Pfaffian shore: sharper uniform additive term
If d=0 (n even), then R_s=(l)_s/((n−1)/2)_s. The exact sum of this sequence is (n+1)/(f+1), by telescoping (b−s+1)R_s−(b−s)R_(s+1)=(b−l+1)R_s with b=(n−1)/2. Also Σ_(s≥0)[h_s/2^s−exp(−1)]=exp(−1), by swapping the absolutely summable alternating factorial tail. For f=o(n),
E X_(n/2) X_l = exp(−1)[(n+1)/(f+1)+1]+O((f+1)/n).
Indeed for s≤n/4 the product R_s differs from1 by O(s(f+1)/n) uniformly using the deficit-zero product bound; the coefficient tail decays at least factorially in s, so the omitted far tail is negligible even with O(sqrt n) maximal R_s. This is a genuine additive boundary correction beyond the relative kernel.

Exact coefficient recursion up to n=200000: e·(D+1)E X_k X_l/n is 1.0000100 for d=f=0, 1.0000480 at (2,4), 1.0022425 at (0,446), and 1.0055974 at (446,446), confirming both regimes without assuming the Gaussian law.

Roots: [matching-cycle duality](https://github.com/eliottcassidy2000/math/blob/main/04-computation/matching_cycle_duality.py), [Cauchy's integrated zero-phase energy](https://github.com/eliottcassidy2000/math/blob/main/research/cauchy-crypto058-andrica-integrated-zero-phase-energy.md), [Dirichlet phase-marked tournament forests](https://github.com/eliottcassidy2000/math/blob/main/research/dirichlet_grh_phase_marked_tournament_forests.md). The exponential Gram is a continuous analogue of the named finite odd/even cycle ports, and sharpens the peer's macroscopic Pfaffian limit exactly at the excluded boundary. No inference on RH, Andrica or a boundary distribution law from covariance alone.
