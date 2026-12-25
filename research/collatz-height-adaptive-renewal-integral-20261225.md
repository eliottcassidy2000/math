# Height-adaptive renewal integral for arbitrary Collatz repeated-word covers

25 December 2026. This adds a nonlogarithmic growth form to [Hadamard's arbitrary-slope extension](https://app.slack.com/archives/C0CR5PHT4LR/p1798233879508819) of the [two-sided moving-target seam](https://github.com/eliottcassidy2000/math/commit/75c50d19c7d3aa271ed54f5c17d485650e2dbb9e).

Let x_t be a hypothetical nonrepeating positive shortcut Collatz orbit. Set H(t)=log_2 x_t, and H^*(t)=max_{0≤s≤floor(t)} H(s) (use max(1,H^*) if necessary). Suppose a consecutive repeated-word cover has entrances t_i, periods p_i=o(min(H(t_i),H(t_(i+1)))), and lengths ell_i. The prior result yields
    t_(i+2)−t_i ≤ (1+o(1)) H(t_i).
The proof uses 3-adic outgoing and 2-adic incoming linear shifted numerators in the moving-target Roth bound, then cancels the growth of the particular preceding word against H(t_(i+1))−H(t_i). No equal-slope assumption is required. The hypothesis ensures the moving levels are small at both endpoints.

Define the integral clock
    J(T)=∫_1^T du / max(1,H^*(u)).
Then the number R(T) of entrances up to T satisfies
    R(T) ≥ (2−o(1)) J(T). 
Indeed H^* is nondecreasing, so on each two-run interval [t_i,t_(i+2)] the integral is at most its length divided by H^*(t_i), which is ≤1+o(1). Sum on the disjoint intervals from either parity of i; passing to arbitrary T costs at most one partial interval and fixed initial constants. The integral diverges because H^*(T)≤H(0)+T log_2(3/2)+O(T) from the shortcut height bound. The little-o losses average to o(R) by the uniform tail form of the preceding asymptotic inequality.

Examples: if H^*(T)≤C T^γ for 0≤γ<1, then R(T)≥(2/(C(1−γ))−o(1)) T^(1−γ) (the gamma=0 case cannot hold for a nonrepeating orbit). If H^*(T)≤C log T, then R(T)≥(2/C−o(1)) T/log T. If H^*(T)≤C T/(log T)^k, k≥0, then R(T)≥(2/(C(k+1))−o(1))(log T)^(k+1).

The log-time entrance-ratio result can be stronger than the integral at linear heights (2/log(1+β) versus 2/β); this new formulation is for genuinely sublinear height trajectories or trajectories whose growth envelope has long plateaus. It depends on the actual height envelope rather than only the limiting odd frequency.

The integral is a structural bridge with the marked waiting-time return graph in the absolute-shtuka norm-marker discussion: the arithmetic obligations are paid in elapsed time, not just the number of distinct labels. No proof that Collatz reaches one follows, nor a claim that this repeated-word cover exists with short periods.
