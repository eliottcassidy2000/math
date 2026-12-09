# Exact parallel depth of a clipped phase ledger

December 9, 2026. Continues the [reachable phase records](slack_seminar_reachable_phase_deficit_profiles_20261209.md), the seminar's serial realization result, and [the base-five phase-cut carry](base5_phase_cut_fractal_and_tensor_carry_20261209.md).

Let phase i have A_i initial tokens, B_i final tokens, and quota g_i on the outgoing edge i→i+1, with A_i+g_(i−1)−g_i=B_i≥0. In a parallel round, any number of tokens may move but no token crosses more than one edge. All indices below are cyclic, including repeated phases for times exceeding q.

By round T+1 any schedule has used edge i at most min(g_i,A_i+X_(i−1)(T)) times, where X counts earlier crossings. The greedy simultaneous schedule uses equality: move every token at i up to the remaining quota on that edge. Induction shows this schedule dominates every other schedule at every edge and time. Iterating the recurrence expands into the minimum of the quota g_i, the initial-token sums plus one earlier quota, and the initial-token sum with no quota. Every intermediate term A_i+⋯+A_(i−j+1)+g_(i−j) is at least g_i because its difference is the sum of the corresponding final occupancies. Thus the exact cumulative count is

    X_i(T)=min(g_i, Σ_(j=0)^(T−1) A_(i−j)).

The first T for which every backward interval sum is at least its quota is the optimal parallel depth. If the total rank is R>0 and the phase order q, then q·ceil(max_i g_i/R) rounds suffice. The serial number of token-edge moves is Σg_i; these are distinct objectives. For a clipped ledger use its reconstructed start A, not the original start that might have been forgotten. With one token and every g_i=b+1, this reduces to the sharp serial depth q(b+1). The recurrence was checked on 103,500 small generated edge/time cases. It assumes no capacity limit per edge other than its total quota and does not apply as written to disjoint-edge scheduling.
