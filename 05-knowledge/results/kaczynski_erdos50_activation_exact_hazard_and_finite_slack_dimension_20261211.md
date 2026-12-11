# The activation gap at its true hazard scale, and a finite-slack dimension bound

2026-12-11. Extends Euler's physical log-log gap frontier for the independent Erdős #50 activation model. This is a model result. In particular, failure of this gap argument to give dimension zero is not a lower bound on the actual support dimension.

Put t_p=log log p and select p independently with q_p=a(t_p)/p (arbitrary finite initial probabilities). Assume a is eventually positive, smooth,
    
    a(t) ≍ log t/log log t,     |a'(t)| ≪ a(t)/(t log t).
    
Write τ_n for the n-th selected t_p and A(t)=∫^t a(v)dv. The selected log-totient sum Z=Σ_p B_p log(p/(p−1)) converges almost surely since Σ q_p/p<∞. Its law is μ.

## Exact extreme-gap threshold on the hazard clock

For fixed real β,γ define an integrated gap event

    ∫_(τ_n)^(τ_(n+1)) a(v)dv
      ≥ log τ_n + log a(τ_n) + β log log τ_n + γ log log log τ_n.

Almost surely it occurs infinitely often if and only if β<1 or (β=1 and γ≤1). The same test with an arbitrary fixed additive constant on the right has the same classification. In particular the exact next scale has the extra log a(t) term from counting possible *activation starts*, rather than starting a fixed physical grid. The classification also holds for arbitrary real start t and its next activation. Beyond these terms one can use the same integral test with further iterated logs.

For a coupling proof, give p a hazard cell of length λ_p=−log(1−q_p) on a single homogeneous rate-one Poisson line. Cell nonemptiness equals B_p in law and is independent across primes. Almost surely only finitely many cells contain multiple Poisson points, because Σ λ_p²<∞. A point lies within λ_p=o(1) of its endpoint. By the Mertens estimate Σ_(p≤u)1/p=log log u+B+O(1/log u) and partial summation,

    Σ_(t_p≤t) λ_p = A(t)+C+o(1).

Here the discrepancy at an endpoint is O(a(t)e^(−t)), while the integrated discrepancy against a' converges absolutely; the difference λ_p−q_p is summable. Thus after a finite random shift in the index the integrated consecutive activation gaps are independent Exp(1) gaps up to errors o(1), with no claim that the unperturbed indicators are themselves exponential. The strong law for the Poisson arrival times gives A(τ_n)/n→1, and a's slow change gives A(t)∼t a(t). Hence log n=log τ_n+log a(τ_n)+o(1); the higher iterated logs likewise change by o(1). The exponential events at deterministic thresholds log n+β log log n+γ log log log n are independent, and their probabilities are 1/[n(log n)^β(log log n)^γ]. Both Borel–Cantelli directions, with ±constant guards for the o(1), now give the classification. Arbitrary starts cannot exceed the preceding activation's integrated gap relative to the eventual increasing threshold. Conversely each selected start itself is an allowed real start. The physical o(1) frontier follows on dividing by a(t), but does not resolve the terms above.

## Dimension upper bound at finite slack

Set D(t)=log t/a(t)−log a(t). Whenever D(t)→d in the extended reals, the law is carried by a set of Hausdorff dimension at most

    min(1,e^(−d)),

with the natural interpretations for ±∞. More precisely μ-almost surely the lower local dimension is ≤e^(−d) when that is nontrivial. In particular at

    a(t)=log t/[log log t−log log log t+d+o(1)]

with a satisfying the stated regularity and fixed d>0, this proves dim_H μ≤e^(−d), despite the ratio of maximum gap scale to prefix cost staying bounded. This interpolates the two sides of the gap proof rather than assigning either side a dimension equal to zero or one.

To prove it, take deterministic starts t_j=4j log(j+2), cap P_j=exp(exp(t_j)), and erase a band of length L_j=log(t_j)/a(t_j) following each start. The blank probability is (1+o(1))/t_j: a changes by o(1) in integrated hazard across these O(log log t_j) bands. Use fresh preceding intervals [t_j−2 log j,t_j]; these and the corresponding blank bands are disjoint across large j. The normalized log-prime sum of the fresh interval, Σ B_p exp(t_p−t_j), has expectation (1+o(1))a(t_j) and variance O(a(t_j)) by weighted Mertens summation, so it is ≤(1+o(1))a(t_j) with probability 1−o(1). For the earlier prefix normalized at t_j−2log j, the expectation is O(a(t_j)); moreover E exp(Σ B_p exp(t_p−(t_j−2log j)))≤exp(O(a(t_j))) because each exponential weight is at most one. Hence that earlier prefix is O(log j) almost surely, by an exponential tail and Borel–Cantelli, and discounting by j^(−2) makes it negligible. The fresh-prefix and blank events are independent within each j and jointly independent across j; their occurrence probabilities have divergent sum.

On these events the selected prime prefix probability is at least exp[−(1+o(1))a(t_j)e^(t_j)]. Indeed −log q_p≤log p eventually, and the inactive penalties sum to O(A(t_j))=o(e^(t_j)); finite initial primes change the realized prefix cost by O(1). Put Q_j=exp(exp(t_j+L_j)). The expected tail beyond Q_j is o(1/Q_j), with a summable ratio to 1/Q_j: using even the all-integer bound, and slow variation of a, it is O(a(log log Q_j)/Q_j); using prime upper bounds or Mertens partial summation improves this to O(a(log log Q_j)/(Q_j log Q_j)). For example on [Q_j, Q_j²] use π(x)≪x/log x and a(t)≪a(log log Q_j); beyond Q_j² use a(log log p)≤p^(1/4) and the summed integer bound O(Q_j^(−3/2)). Thus the actual tail is at most 1/Q_j eventually almost surely, and an independent candidate tail lies below that cutoff with probability 1−o(1). Around the realised Z, the μ-ball of radius 2/Q_j therefore contains the whole specified prefix and blank event combined with this candidate-tail condition. Along infinitely many j,

    [−log μ(B(Z,2/Q_j))]/log Q_j ≤ (1+o(1)) a(t_j)e^(−L_j)=e^(−D(t_j))+o(1)

when the right side stays bounded. The standard lower-local-dimension covering criterion gives the asserted upper bound for a full μ-measure set. These steps use the actual model, not an approximation to unweighted prime counts, and do not address a putative positive finite totient derivative at a fixed exceptional point.
