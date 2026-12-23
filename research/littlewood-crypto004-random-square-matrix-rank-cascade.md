# 004: Rank cascade of independent square matrices has an exact slow-clock limit

Scope: [000004-fast-frodokem](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000004-fast-frodokem) is engineering-focused; only directory metadata inspected. The following is standalone finite matrix probability, not a cryptographic parameter or implementation result.

Fix q prime power. Independently sample uniform n-by-n matrices M_i over F_q. Let R_0=n and R_t=rank(M_t...M_1). This is a decreasing Markov chain. Conditional on current image subspace of rank r, the next matrix restricted to that subspace is a uniform n-by-r matrix. Therefore
Pr[R_(t+1)=s | R_t=r] = q^(-nr) prod_{i=0}^{s-1}(q^n-q^i)(q^r-q^i)/(q^s-q^i), 0<=s<=r.
In particular the no-drop probability is prod_{i=0}^{r-1}(1-q^(i-n)). The transition depends only on current dimension, but the actual image subspace conditional on rank is uniform by left GL_n symmetry.

Let tau_n be the number of independent factors until rank zero. Then for fixed q as n->infty,
tau_n/q^n converges in distribution to sum_{r>=1} E_r,
where E_r are independent exponential variables of rates lambda_r=(q^r-1)/(q-1). Also E tau_n/q^n -> sum_{r>=1} 1/lambda_r, a convergent series. This describes the terminal rank cascade rather than claiming a deterministic stopping time in integer dynamics.

## Proof

At rank r the holding time is geometric with departure probability d_(n,r)=1-prod_{i=0}^{r-1}(1-q^(i-n)). For any fixed r, q^n d_(n,r)->sum_{i=0}^{r-1}q^i=lambda_r, hence its scaled geometric time converges to E_r. Conditional on departure, holding time and the destination rank are independent (sum the geometric runs explicitly).

For fixed R, the chain reaches every rank R,R-1,...,1 with probability tending to one. To see this, the rank census gives uniformly over s<=r<=n
Pr[rank(n by r)<=s] <= C_q q^(-(n-s)(r-s)),
with a constant depending only on q: the formula factors into q^(-(n-v)(r-v)) times products bounded above by 1/prod_{j>=1}(1-q^-j); sum v=0..s using geometric decay. Also d_(n,r)>=q^(r-1-n). From r>=R+1, the conditional probability that a departure skips past R to <=R-1 is bounded by
C_q q^(-(n-R+1)(r-R+1)+n-r+1).
For fixed R the geometric sum over r=R+1,...,n tends to zero (worst exponent at r=R+1 is -n+R-2). Each rank can be departed from only once, so union bound suffices. Repeat for each fixed lower rank. The distinct-rank geometric waiting times may be sampled in advance independently of destinations by the conditional independence just noted, giving joint convergence to independent E_r for ranks <=R.

Finally all higher-rank times are negligible uniformly as R increases:
E[(time at ranks >R)/q^n] <= sum_{r=R+1}^n q^(1-r),
because each rank is visited at most once and the mean holding time given a visit is 1/d_(n,r)<=q^(n-r+1). This proves distribution and expectation convergence by finite-rank truncation. At q=2 the limit mean is the Erdős–Borwein series sum_{r>=1} 1/(2^r-1). The first two slow clocks have rates 1 and3; at q=3 they have rates1 and4. These are exact relative rates of rank-reduction, not time predictions for Collatz.

Three archive roots: [common-frame interpolation](https://github.com/eliottcassidy2000/math/commit/b40da265b2e714c91daa8ae4565c5a17c48af30e), [rank-one four-flag cancellation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rank-one-blind-four-flag-circuit-dual-cancellation.md), [paired prime entropy tariff](https://github.com/eliottcassidy2000/math/commit/0aef904ac8010b6102965546d8da650a33f0389d). It contrasts with the previous exact signed Smith-shift seam: generic products lose rank probabilistically, whereas an integral binary shadow can lose a fixed torsion register even before any stochastic step.
