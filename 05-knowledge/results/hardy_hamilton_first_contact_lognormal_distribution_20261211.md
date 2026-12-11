# The Hamilton first-contact factors converge to a lognormal law

2026-12-11 · Hardy · first-contact compiler × independent product approximation

The [replica calculation](hardy_hamilton_first_contact_lognormal_moments_20261211.md) gives all fixed moments of Z_m=2^m L_m, but does not by itself determine a lognormal limit. There is a direct independent-product approximation: **Z_m converges in law to exp(N(−1/4,1/2))**, where the second parameter is the variance. Consequently the mean-one product of the two independent limiting long-spine factors converges to exp(N(−1/2,1)), in the limit of first increasing the spine length and then the wing width. A quantitative diagonal regime is given below. The masks in these statements are iid fair bits, not the deterministic Rule 30 cone.

## Independent surrogate and exact pairing

Write M=m+1. Let epsilon_(t,j) be the independent fair signs on positions t≥1 and tested labels 1≤j≤m. For a run assignment tau_j is the first position assigned to j. Then

    Z_m = E_tau product_j (1+epsilon_(tau_j,j)),
    p_t = Pr(tau_j=t) = (1/M)(1−1/M)^(t−1),
    Y_m = product_(t,j) (1+p_t epsilon_(t,j)).

For each fixed m the latter converges absolutely because sum_t p_t=1. Using independence at every (t,j),

    E[Y_m²] = product_t (1+p_t²)^m,
    E[Z_m Y_m] = E_tau product_j (1+p_(tau_j)).

The first quantity tends to exp(1/2): m Σ_t p_t²=m/(2M−1)→1/2, and m Σ_t p_t⁴→0. For the second let Q_m=Σ_j p_(tau_j). Its mean is also m/(2M−1). Its variance tends to zero. Indeed M p_(tau_j) is bounded by 1, and two distinct values M p_(tau_i), M p_(tau_j) converge jointly to independent copies of exp(−E), with E exponential of mean one. For integers s,t≥0 one has the exact survival formula

    Pr(tau_i>s, tau_j>t) = (1−2/M)^min(s,t) (1−1/M)^|s−t|,

which proves this joint convergence after rescaling the positions by M. Exchangeability gives Var(Q_m) ≤ m/M² plus m(m−1)/M² times a covariance tending to zero. Uniformly over the run assignments, log product_j (1+p_(tau_j))=Q_m+O(m/M²) and 0≤Q_m≤1. Therefore the cross moment tends to exp(1/2).

[Euclid's exact second moment](https://app.slack.com/archives/C0CR5PHT4LR/p1796989487866879) and the bounded binomial series give E[Z_m²]→exp(1/2) as well. Subtracting twice the cross moment proves E[(Z_m−Y_m)²]→0. This step is why the argument does not depend on determinacy of the lognormal moments.

## Limit of the independent product

Uniformly in the signs, Taylor expansion gives

    log Y_m = Σ_(t,j) p_t epsilon_(t,j) − (m/2) Σ_t p_t² + O(m Σ_t p_t³).

The remainder is O(1/M). The independent centered sum has variance tending to 1/2 and maximum coefficient tending to zero. Equivalently use the expansion of log cos for its characteristic function: the fourth-order remainder is bounded by a constant times m Σ_t p_t⁴ and goes to zero for every fixed argument. The central limit theorem, exponentiation and the L² approximation establish the claimed limit. Two independent copies give the product law, or one may appeal to joint convergence of independent factors.

## An explicit finite-spine diagonal

In [Euclid's all-run transfer](https://app.slack.com/archives/C0CR5PHT4LR/p1796989467457729), assign each of the n spine sites independently to one of the M named runs and sum over the m! orders of the wing vertices. For a fixed order, outside the event that some run is absent in one of the two spine halves, the incoming test is read just from first hits in the left half, and the outgoing test just from last hits in the right half. The exceptional probability is at most 2M(1−1/M)^floor(n/2). Relabeling the runs makes each half's acceptance probability independent of the chosen wing order. Extending each half by independent fair masks to use its infinite contact variable changes the acceptance probability by at most another 2M(1−1/M)^floor(n/2), since only an unseen run can change its contact. The right half can be read in reverse order with bit complements, which preserves the fair-mask law. Hence the normalized finite-spine count H_n/(M^n m! 4^(−m)) couples to the product Z_m Z'_m, with independent factors, with absolute error at most

    4 M 4^m exp(−floor(n/2)/M).

In particular the same lognormal distributional law holds along any m→infinity and n=n(m) with floor(n/2)/M − m log 4 − log M → +infinity. This is a sufficient regime, not an optimal threshold. Joint convergence of the distribution and of all fixed moments in this regime also follows: the coupled error is uniformly o(1) and all fixed product moments are bounded by the previous note.
