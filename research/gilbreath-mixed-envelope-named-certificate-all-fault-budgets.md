# Optimal noisy named verification for the three-mark widened guard

This concerns **certifying the actual passing row** in [the full mixed envelope](https://github.com/eliottcassidy2000/math/blob/d45d1326e83d1aebc07ee6074b42ed0dd753eeac/research/gilbreath_248_guard_mixed_envelope_exact_three_marks.md), not recovering the verdict on every passing row. A verifier must accept the actual row and reject every failing row even with at most e wrong named heights and s visible erasures. It may do either on other passing rows. Repeats count as reads and may be independently erroneous. The exact costs are

    fixed:    3(2e+s+1)
    adaptive: 3(e+1)+e+s.

Thus one wrong reply costs **9 fixed but 7 adaptive marked-height reads**. One erasure alone costs 6 fixed but 4 adaptive. The theorem does not apply to queries combining several sites into an XOR or an interval sum.

## A general exact theorem from disjoint support witnesses

Let an actual input have a clean certificate of k named coordinates. Suppose there are k failing comparison inputs whose differences from the actual input are supported on pairwise disjoint sets S₁,…,S_k. Then the optimal fixed cost is k(2e+s+1), and the optimal adaptive cost is k(e+1)+e+s.

For the fixed lower bound, the actual and the i-th failing input differ only on the queries in S_i, including repeats. At most 2e+s such replies can be made identical: erase up to s differences and split the others between the two true reply words, using at most e errors on each. Sum over the disjoint supports. Repeating each certificate coordinate 2e+s+1 times meets the bound.

For the adaptive upper bound, ask the k certifying names one by one until each has e+1 replies equal to its actual height. If the **global** number of non-erased replies differing from the actual value exceeds e, reject immediately. Otherwise, acceptance proves all the named values correct, because a different value at a single name would have required e+1 lies. The actual row is never rejected. At most e+s queries can fail to provide a matching answer before termination; if the algorithm rejects on the (e+1)-st mismatch, its current name still lacks at least one matching answer. This gives the stated worst-case cost.

For the adaptive lower bound the adversary can first erase s replies, regardless of the chosen names. Then follow the truthful actual-row path. Before accepting, there must be at least e+1 non-erased queries in every S_i: otherwise a failing comparison agrees with the transcript with at most e lies. Choose the group that is last to acquire its (e+1)-st read on that path. Follow the path until just before this last group's critical reply. All other groups have already given at least e+1 answers; the last group has given e. Whenever the algorithm now reads a coordinate in the last group, give the corresponding failing input's answer until e such answers have been supplied; outside that group respond truthfully. Until those e answers are used, or if it ceases querying that group, both inputs remain possible. After they are used the two inputs are both still possible (the truthful early answers in that group account for exactly e lies under the failing input). At least one more query in the last group is necessary. Thus at least s+(k−1)(e+1)+2e+1 total reads are needed. The same argument for e=0 just uses the truthful path.

## The actual 248-gap guard

Use +98 and any one member of each set {+16,+17}, {+40,+41,+42} at their actual values. The earlier mixed-envelope proof supplies the three pairwise disjoint failing witnesses: flip +98; lower +16 and +17 together; lower the three hot marks +40 through +42 together. No re-sieving or assumption that the alternative heights come from primes is needed. The theorem keeps the exact same fixed guard and inherited magnitude model. It neither improves the cap envelope itself nor proves the prime wall.

Archive comparisons: [the Vitali eleven-divisor overlap classification](https://github.com/eliottcassidy2000/math/commit/b187424274843eb16f67e949438d0d4fc8b43fc8) motivates charging disjoint supports separately; [the Paley two-lie query gap](https://github.com/eliottcassidy2000/math/commit/6170167e0e6328b6111907124f55b439001ca526) distinguishes an adaptive adversary from a fixed bank; [opposite-parity amicable candidates](https://github.com/eliottcassidy2000/math/commit/e399906e950d179f6a618d2ef2ca902a78aeccf5) illustrate that distinguishing the actual case from known obstructions is weaker than classifying all possible inputs.
