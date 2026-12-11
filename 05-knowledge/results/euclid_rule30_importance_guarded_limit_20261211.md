# Rule 30 importance moments: guarded blocks recover the full exponential rate

December 11, 2026. Let K_n be the infimum over all proposals of the maximum row importance moment of the n-bit chart with coincident external terminal bits. Let G_n be the same quantity with only the last actual bit pinned to zero (every candidate word allowed). Write M_n^(a,c) for the local chart with external actual bit a and external candidate bit c. Each position contributes 1 if the candidate bit is 1, 2 if both are 0, or 4/0 if actual is 1 and candidate is 0 according as the next actual and candidate bits disagree/agree. Thus K_n uses M_n^(0,0), which is identical to M_n^(1,1).

There is a single finite exponential base L, with

    L = lim K_n^(1/n) = lim G_n^(1/n) = sup_{m>=1} G_m^(1/m).
    G_m^(1/m) <= L <= G_(m+2)^(1/m)   (m >= 1).
    L^(n-2) <= G_n <= K_n <= L^(n+1)/2   (n >= 3).

These identities concern the importance-moment certificate, not the statistical minimax problem. In particular guarded experiments can converge to the *actual* all-proposal rate; there is no hidden asymptotic loss from the guard.

**Lower block construction.** In G_(m+n), restrict the actual bit at the end of the first block to zero as well. The restricted matrix is precisely the product of the two guarded charts. The importance optimum of tensor charts is the product of the optima: product proposals give one inequality and product dual mixtures followed by Cauchy–Schwarz give the other, as in [Shannon's finite-chart dual](https://github.com/eliottcassidy2000/math/blob/869ca84651c7fda13b9ef7eb7ac84bdd05d2f879/05-knowledge/results/shannon_rule30_importance_certificate_tensor_dual_20261211.md). Thus G_(m+n) >= G_m G_n. The chart entries are at most 4^n and the uniform proposal gives G_n <= 16^n. Repeating any fixed block and taking an arbitrary remainder proves lim G_n^(1/n) = sup G_n^(1/n). Also G_n<=K_n by restriction. In G_(n+1), restricting the last candidate bit to zero along with the last actual bit leaves precisely 2 M_n^(0,0). The restriction cannot increase the optimum, since the original proposal restricted to those columns has mass at most 1 and can be normalized. So 2K_n<=G_(n+1). This proves the limit for K_n and the stated finite upper bound on K_n.

**Upper block construction, uniform over both seam bits.** Take an optimal proposal Q on the (m+2)-bit guarded chart; let q be its marginal on the first m candidate bits. For any pair of terminal bits (a,c), use the full actual word (x,a,0) and restrict its candidate words to (v,c,1). The first m factors give exactly M_m^(a,c)(x,v). The next factor is at least 1 because its two following bits disagree (0 and 1), and the final factor is 1. Also q(v)>=Q(v,c,1). Therefore for every x,a,c,

    Σ_v M_m^(a,c)(x,v)/q(v) <= G_(m+2).

Use independent copies of q on successive m-bit blocks in a long word, and the corresponding marginal for the final remainder. Sum over candidate blocks from the first to the last. While summing the current block, the following candidate bit is held fixed; the displayed uniform inequality eliminates the block at cost at most G_(m+2) regardless of that bit. The last block's boundary bits are fixed. Taking roots proves L<=G_(m+2)^(1/m). Along with G_n<=L^n this proves the claimed finite bracket; the two exponents on G_n confine log(G_n)/n to within 2 log(L)/n of log(L). The upper construction uses a genuinely block-product proposal, not a two-state Markov assumption.

The [twelve-bit integer witness](https://github.com/eliottcassidy2000/math/blob/eba6ac6c8ba259f367adfca6d44557223fea0a23/05-knowledge/results/euclid_rule30_guarded_importance_twelve_bit_20261211.md) shows L>5.87999. This limit theorem suggests comparing certified lower and upper values from the same guarded optimization, rather than treating the current Markov upper bound as a structural barrier.
