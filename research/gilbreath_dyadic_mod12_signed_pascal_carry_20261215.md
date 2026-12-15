# A signed Pascal carry is the extra mod-12 mark at a dyadic prime-panel meeting

This extends the [mod-six loss-parity gate](https://github.com/eliottcassidy2000/math/blob/b383bdc36c0348e7ced24c61b4dfb150d58239a7/research/gilbreath_two_maximal_panel_exits_loss_parity_at_meeting_20261215.md) and the [dyadic Rule 90 parity gate](https://github.com/eliottcassidy2000/math/blob/038f84f49cfc4fdfac9b68877715b2b5426fbf02/research/gilbreath_dyadic_maximal_mod6_panel_meeting_mod6_gate_20261215.md) by one **integer** digit. It is a local formula, not the anchored Gilbreath wall.

Take an increasing odd tape P₀,…,P_N with N=2^s, s≥1, and q_i=(P_i−1)/2. The initial half-gap row u_0 is Δq where Δx_j=x_{j+1}−x_j. For k≥1 let d_{k,j}=(Δu_{k−1})_j, u_{k,j}=|d_{k,j}| and c_{k,j}=max(−d_{k,j},0). Then u_k=Δu_{k−1}+2c_k. Iterating this exact integer identity gives the meeting H=u_{N−1,0}:
    H = (Δ^N q)_0 + 2 Σ_{k=1}^{N−1} (Δ^(N−1−k)c_k)_0.

For 0<j<N, the valuation of binom(N,j) is s−v₂(j), since binom(N,j)=(N/j)binom(N−1,j−1) and the second binomial is odd by Lucas. Hence mod 4 the baseline uses precisely the two exterior primes and the center prime. Define C as the XOR of the flags [d_{k,j}<0 and d_{k,j} odd] at (k,j) with j a submask of N−1−k. Reduction of the remaining convolution mod 2 yields the exact formula
    H ≡ q₀+q_N+2q_{N/2}+2C (mod 4).
The address stencil consists of 3^s−2^s sites: sum 2^popcount(r) over 0≤r≤N−2. It reads only comparisons that went against the fixed orientation *and* had odd integer difference. Parity of a triangle cell alone cannot replace that flag. This stencil count is not a claim of minimality among nonlinear decoders. Modulo higher powers of two the same integer identity works with binomial coefficients modulo the required precision rather than with a new empirical color rule.

For a maximal mod-six prime core of length N−1, let b be the total collar loss parity. Combining the independent mod-three gate gives
    12 | H  iff  b=1 and q₀+q_N+2q_(N/2)+2C≡0 mod 4.
It follows that the two exteriors mod 24, the center mod 8, and the collar loss bit still need the signed Pascal carry. This extra bit is genuinely needed on actual primes. The consecutive windows
    (2273,2281,2287,2293,2297)
    (10889,10891,10903,10909,10937)
both have maximal three-prime core, exterior residues (17,17) mod 24 and center 7 mod 8. Both have odd loss parity. The first has C=1 and H=0, the second C=0 and H=6. They differ modulo 12 though they agree modulo 6. A sieve below two million checked the formula and stencil count on all 9,714 interior maximal dyadic cores of length at least three in that range (9,538 at N=4 and 176 at N=8).

[Replay](./gilbreath_dyadic_mod12_signed_pascal_replay_20261215.js).
