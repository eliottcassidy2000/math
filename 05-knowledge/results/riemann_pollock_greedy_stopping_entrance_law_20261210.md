# The strict greedy Pollock stopping time has a log-periodic limit law

December 10, 2026. The [fixed-depth and tightness results](https://github.com/eliottcassidy2000/math/commit/a351da463e306f316486c955b722136d910948a7) locate the strict greedy stopping time to within O(1) of log log X / log(3/2). Its bounded fluctuations also have a precise limit along the multiplicative phase of log X. The main tool is a Markov chain on **prefix lengths**, not on one deterministic remainder.

Let T_n=n(n+1)(n+2)/6, Δ_n=T_(n+1)−T_n, ρ=2/3 and M=6^(2/3)/2. Write F_k(N) for the chance that greedy stops within k moves for an input uniform on {0,…,N−1}. There is a continuous function H on (0,∞) such that whenever N,k→∞ and ρ^k log N→τ>0,

    F_k(N) → H(τ).

It has an exact initial plateau: H(τ)=1 for 0<τ≤τ_*, and 0<H(τ)<1 for τ>τ_*. Here τ_*≈0.350877713845 is computable from the recurrence below. Also H(τ)→0 as τ→∞. This describes the algorithm's stopping time, not the best possible number of tetrahedral summands.

## Exact chain and an entrance formula

For a current prefix of length n, choose U uniform on [0,1), locate the greedy cell containing floor(nU), and let n' be that cell's length inside the prefix (truncate only the last cell). Conditional on the chosen cell, the remainder is uniform on {0,…,n'−1}. Thus iterating the length chain with fresh independent uniforms gives the exact recursion F_k(N)=E F_(k−j)(N_j).

Let V_i independently uniform on [0,1), and put

    S = ∑_(i≥0) ρ^i (log M + ρ log V_i),
    H_m(τ) = E F_m(max(1,floor(exp(ρ^(−m)τ + S)))).

The series converges almost surely, and S has a continuous distribution. Then H is the limit of H_m as m→∞, with error O(exp(−cτ ρ^(−m))) for τ in compact positive intervals (for sufficiently large m). The finite F_m in this procedure is the exact greedy-cell recursion, so the entrance formula does not need a continuous approximation at small lengths.

Here is the coupling. At length n a transition is from an untruncated cell except with probability O(n^(−1/3)). On U≥n^(−1/4), also excluding that truncation, its logarithm is

    log n' = ρ log n + log M + ρ log U + O(n^(−c₀))

for an absolute c₀>0, by Δ_g(r)=M r^ρ(1+O(r^(−1/3))) for r=floor(nU). Use the same uniforms to define the affine recursion Z_j=ρ Z_(j−1)+log M+ρ log U_j, starting at log N. Its noise sums have uniformly bounded exponential moments in a neighborhood of zero (the geometrically weighted product of the one-step transforms converges). Thus the probability that Z_j drops below half of ρ^j log N at any j≤k−m is O(exp(−cρ^(k−m)log N)): sum the tail bounds along the geometrically increasing reverse scales. On that high-probability event, and before the first exceptional actual transition, the two processes remain on logarithmic scales ≫ρ^j log N. The sum of the conditional probabilities of exceptional transitions is bounded by the same exponential, and the damped sum of the remaining transition errors bounds |log N_(k−m)−Z_(k−m)| by O(exp(−cρ^(k−m)log N)).

For integer n,n' the function F_m changes by at most 2|log n−log n'|, since its numerator is a prefix count whose increments are between zero and the increment of the prefix length. Rounding exp Z down adds another exponentially small error in log on the good event. The affine reference distribution at j=k−m tends to ρ^(−m)τ+S, with no mass at a rounding boundary. This shows that limsup |F_k(N)−H_m(τ)| has the stated exponentially small bound. Taking a common sequence for each τ (for example N≈exp(τρ^(−k))) makes the H_m Cauchy, and the bound is uniform on compact positive intervals. Each H_m is continuous by the continuous law of S and bounded convergence. This proves the limit and its continuity.

## The first failure gives the exact plateau endpoint

Let a_k be the least input that needs more than k greedy moves. Then a_0=1 and

    a_(k+1) = T_n + a_k,    n=min{j: Δ_j>a_k}.

Indeed no shorter cell can contain a remainder needing more than k moves, and the first eligible cell first fails at remainder a_k. In particular a_k begins 1,2,3,7,17,52,217,1757. Since n=√(2a_k)+O(1),

    a_(k+1) = (√2/3) a_k^(3/2) (1+O(a_k^(-1/2))).

It follows that ρ^k log a_k tends to a finite τ_*. Positivity follows by starting at a sufficiently large a_k: the normalized sum of the bounded additive errors in log is then smaller than the initial normalized log. In particular

    τ_* = ρ^k [log a_k + 2 log(√2/3)] + O(ρ^k a_k^(-1/2)),

which gives the reported numerical value.

For τ<τ_* all inputs in the prefix eventually succeed, and continuity handles τ=τ_*. For τ>τ_*, choose a large fixed m. The reference log-length ρ^(−m)τ+S exceeds log a_m by a growing gap as m increases. The same coupling gives a positive probability, bounded away from zero as N,k→∞ at that τ, that the actual length N_(k−m) lies strictly above a_m and below some finite constant depending on m and τ. That finite prefix has at least one failure, proving H(τ)<1. A finite upper bound on the intermediate length with positive probability also guarantees H(τ)>0, since every nonempty prefix includes zero. Finally the [uniform greedy count bound](https://github.com/eliottcassidy2000/math/commit/a351da463e306f316486c955b722136d910948a7) gives H(τ)≤C exp(−τ), establishing the last assertion.

Thus taking more terms moves through a continuous phase law, not a single scale-independent stopping distribution.
