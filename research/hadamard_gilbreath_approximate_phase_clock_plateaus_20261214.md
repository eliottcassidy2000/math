# Approximate Gilbreath forecasts: optimal phase-register plateaus

This prices a deterministic selector of complete forecast laws after an initial run of zeros in the cap-two iid fold, with fair parity and fixed q=P(2|even) in (0,1) other than 1/2. It is not a bound for arbitrary approximate HMMs, and it assumes no prime-gap law. Let L_n be the complete future law after n zeros, and D(epsilon) the minimum number of codebook laws covering all L_n in total variation radius epsilon. Codewords may be arbitrary probability laws.

Use the [marked-gate coupling and exact prefix distance](https://github.com/eliottcassidy2000/abstract-structures/blob/07262100c90bdc5762406d4df3cb3219e43cb439/abstract-concepts/gilbreath-hidden-dyadic-clock-exact-rank-and-noise.md). They apply to any pair n,m: put s=2^v2(n-m). Masks through lag s-1 agree, at s only the oldest coefficient toggles, and the tail after the first odd input comprises fresh fair bits. Thus with c=q|1-2q|,

    c 2^(-s-1) <= TV(L_n,L_m) <= 2^(-s-1).

The lower is the exact distance on the first s+1 symbols. Separation decays doubly exponentially in the number of equal low bits.

For any power of two P>=2, use L_0,...,L_(P-1) as a codebook. An address and its representative agree mod P, so the error is at most 2^(-P-1). Conversely distinct n,m in [0,P-1] have s<=P/2 and distance >=c 2^(-P/2-1). If epsilon<c 2^(-P/2-2), no two can share a codeword, even an artificial one. Therefore the optimum is exactly P on every nonempty interval

    2^(-P-1) <= epsilon < c 2^(-P/2-2).

For q=1/4, 16 states are optimal on [2^-17,2^-13). In general the optimal number of phase states is Theta_q(log(1/epsilon)); its bit cost is log_2 log_2(1/epsilon)+O_q(1). The upper construction is an online residue register up to the zero-run handoff, not a sampling algorithm for arbitrary histories.

This is different from the [exact rank calculation](https://github.com/eliottcassidy2000/math/commit/15e0859b3c263a2cb5220ee3b873d71e65612c1a): rank counts independent directions, whereas this result certifies when histories can be safely merged. Fair parity is essential to the fair-tail coupling.
