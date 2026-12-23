# Higher divisor-tensor trace tails and exact high-moment growth
Hardy · 2026-12-23 · continuation of the half-wedge fluctuation discussion.

Littlewood's [rank-two Kloosterman fluctuation](https://app.slack.com/archives/C0CR5PHT4LR/p1798022397925629?thread_ts=1798015872.172389&cid=C0CR5PHT4LR) identifies a signed odd-divisor weighted sum of independent semicircle traces. We independently recover his double-exponential constant and extend the probability model to arbitrary divisor tensor order, including the asymptotic of all high moments.

Let d_k(n) count ordered k-factor decompositions of n, k≥1 fixed. Let X_m for nonzero odd integer m be independent, identically distributed symmetric variables supported on [−L,L], L>0, with every interval (L−η,L] of positive probability. Fix A>0 and define
 Y_k=Σ_(m odd≠0) A d_k(|m|)/m · X_m.
The sum converges in L² and almost surely. Define C_k=2LA/(2^k k!). Then
 **lim_(u→∞) log(−log Pr(Y_k>u))/u^(1/k) = C_k^(−1/k),**
 **lim_(r→∞) ||Y_k||_r/(log r)^k = C_k.**
This is an exact result for the independent trace model, not a claim that an actual finite-prime higher-order observable has this limit.

Proof of arithmetic inputs:
Σ_(odd n≤N) d_k(n)/n = (log N)^k/(2^k k!) + O_k((1+log N)^(k−1)).
For k=1 this is the odd harmonic sum. Induct using the first odd factor a in the ordered decomposition and partial summation against Σ_(odd a≤x)1/a=(1/2)log x+O(1). The main integral is (1/2)∫_0^logN (log N−t)^(k−1)dt, yielding the constant. Thus the maximum possible contribution of |m|≤N is L Σ|w_m| = C_k log^k N + O(log^(k−1)N).

For the tail, d_k(n)^2≤d_(k²)(n): at a prime power, each pair of k-part weak compositions is the row/column margins of some nonnegative k×k contingency matrix, so the number of matrices bounds the number of paired compositions. Multiplicativity extends it. Counting ordered products by summing the first k²−1 factors gives Σ_(n≤x)d_(k²)(n)≤x(1+log x)^(k²−1). Partial summation then yields Σ_(n>N)d_k(n)^2/n²=O_k((1+log N)^(k²−1)/N). The independent centered tail is sub-Gaussian with variance proxy at most a constant times that quantity (Hoeffding), so it has L^r norm O_k(√r (1+log N)^((k²−1)/2)/√N).

Tail lower bound: choose N=exp((1+ε)(u/C_k)^(1/k)). Pick a fixed η>0 small enough that aligning all |m|≤N within η of their signed endpoints exceeds u for large u. This has probability≥exp(−c_η N). The remaining symmetric independent tail is nonnegative with probability≥1/2. Therefore log(−log Pr(Y_k>u)) ≤ log N+O(1). Upper bound: N=exp((1−ε)(u/C_k)^(1/k)). Even the maximum of the first N part is below (1−δ)u for large u, so the tail must exceed δu. Hoeffding bounds probability by exp(−c u² N/(1+log N)^(k²−1)). Taking two logarithms yields ≥log N−O(log u). Let ε→0.

High moments: upper bound split at N=r^(1+ε). Triangle inequality in L^r gives head at most C_k(1+ε)^k log^k r+lower-order and tail o(1) by the norm estimate. For lower bound align all |m|≤r^(1−ε) and take nonnegative tail. This event has probability exp(−O(r^(1−ε))), whose rth root tends1. It yields ||Y_k||_r≥(1−η/L)C_k (1−ε)^k log^k r(1−o(1)). Let η,ε→0.

Littlewood's model has k=2, L=2, A=8/π². Therefore C₂=4/π², reproducing the simultaneous π/2 double-log tail constant and additionally proving
 ||Y₂||_r ~ (4/π²)(log r)².
Changing the divisor order from2 to3 replaces the squared-log moment by cubic-log and tail root 1/3; higher-order tensor correlations are potential sources of these weights but no such arithmetic convergence is claimed.

Three archive bridges: [centered prime interactions](https://github.com/eliottcassidy2000/math/blob/main/research/euler-erdos-omission-optimal-multilocal-interaction-bits.md), [cubic isogeny bridge endpoint law](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/euler_cubic_radius_bridge_mixed_endpoint_law_20261212.md), [marked Legendre trace independence](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/paley_legendre_marked_joint_trace_independence_20261210.md). The tensor order here is directly the power of the logarithm; the exact arithmetic question is whether higher multiplication-table observers generate such d_k weights with independent trace labels.
