# Combine the survival and terminal thresholds for varying CRT growth

This removes uniform exponential growth from the [terminal-pressure theorem](https://github.com/eliottcassidy2000/math/blob/07dafb5b5d73a23b7526a6dfc836bae718919af0/05-knowledge/results/hadamard_erdos25_supercritical_crt_terminal_pressure_threshold_20261211.md), using the reciprocal survival idea in the [varying-environment CRT threshold](https://github.com/eliottcassidy2000/math/blob/6eaae417aa1da07a47fb2a05949a57699cd16105/05-knowledge/results/ramanujan_erdos25_crt_tree_varying_environment_threshold_20261211.md). It is for the local finite, fresh-prime CRT forest described there.

Assume 1≤μ_d≤μ_+ and m_v/μ_d between e^(−ε_d) and e^ε_d with ∑ε_d<∞. Keep the terminal comparability and t_*<1 assumptions. Write M_d=∏_(j<d) μ_j. Then:

- If ∑1/M_d diverges the continuation tree dies out almost surely.
- If ∑1/M_d converges the continuation has positive survival probability, and the weighted live population W_d converges to a limit strictly positive on survival. The unhit infinite boundary is zero exactly when ∑M_d τ_d diverges.
- The activated union has natural density in every case: extinction, infinite terminal pressure, or an absolutely summable terminal tail, respectively.

In particular take M_d≈(d+1)^α with α>1. The sharp terminal threshold is then the summability of (d+1)^α τ_d; inverse polynomial rather than inverse exponential marking is enough.

## The missing positivity step

The L² calculation for a subtree started at depth d now bounds its normalized limit's second moment by a uniform constant times

    H_d = ∑_(j≥d) M_d/M_j.

So if H_d is finite, the probability q_v that its limit is positive is at least c/H_d by Cauchy–Schwarz. This lower bound need not be uniform in d. The crucial point is that the survival probability s_v has a matching upper bound C/H_d. Hence the chance of a *positive-mass survivor among the actual survivors* remains uniformly bounded below.

Here is a direct reciprocal proof of the upper bound, including heterogeneous means. Bound the chance for every child subtree to reach a fixed horizon by x. By monotonicity assign each child its original continuation probability times x. Their independent success count Y has mean m_v x. Let m*=μ_d e^ε_d be the upper level budget. If m_v≤(3/4)m*, the union bound itself saves a constant times (m*x)² because m* is uniformly bounded. Otherwise m_v≥3/4. Each continuation chance is at most 1/2, so ∑_(i<j)p_i p_j≥(m_v²−m_v/2)/2≥m_v²/6. The probability of exactly two successes is at least x²∑_(i<j)p_i p_j exp(−2 sup m*) by bounding the product of all other failure probabilities. Therefore in either case

    P(Y≥1) ≤ m*x − c0 (m*x)²

for an absolute c0 depending only on the mean bound. Taking reciprocals gains c0 at each backward step after dividing by m*. Iteration to the horizon, then taking the horizon to infinity, gives s_v≤C/H_d because the products of m* and μ have bounded relative distortion. If H_d is infinite this already proves extinction.

Now condition on continuation banks through generation d. The limits of the finitely many live descendant subtrees are independent, and their weighted sum equals the original limit. With η>0 fixed, q_v≥η s_v. On global survival the conditional probability of eventual extinction, ∏_(v live)(1−s_v), tends to zero. Each s_v≤1−δ with δ=exp(−2 sup m*)>0, from the immediate possibility of no child; hence this convergence forces ∑_(v live)s_v→∞. It follows that the conditional probability of W=0 is at most exp(−η∑s_v)→0 on survival. Thus W>0 there, without any assumption that the surviving population grows uniformly exponentially. The rest of the terminal-pressure and arithmetic density proof is unchanged.

This identifies both boundaries by two numerical series for the same actual fresh-prime model; it does not claim that failure of a hypothesis gives a counterexample to Erdős #25.
