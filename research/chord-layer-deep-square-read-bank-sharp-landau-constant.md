# The deep prime-power square-read bank has sharp leading constant 2

[Euler's Landau-budget result](./chord-layer-square-reads-landau-budget.md) gives constants between 1/2 and 2 when several modular square reads are charged by the sum of their moduli. The upper constant is sharp at fixed odd p as m=p^e→∞: to determine gcd(m,j) on 0≤j≤(m−3)/2 from clean reports j² mod m_i, the minimal sum S satisfies

    S = (2+o(1)) (log m)² / log log m.

In fact every bank of polylogarithmic total cost that works has lcm at least m^(2−o(1)). Even though the target is only a gcd label, a cheap bank cannot use an LCM materially smaller on a logarithmic scale than the one that recovers the square itself. The argument uses smoothness of the actual LCM, not any independence assumption on CRT choices.

## A balanced factor split manufactures a mixed collision

Write M=lcm_i m_i. Every prime power dividing M is at most S. Write M=p^a C with p∤C. Take s=p^ceil(a/2) (one when a=0), and restrict both tested offsets to multiples of s. Their squares automatically agree on the whole p-primary part of M. Since s is coprime to C, it remains to find a collision of the reduced squares mod C, with one reduced offset divisible by p and the other not. That makes the original p-gcd labels different, because ceil(a/2)<e for polylogarithmic S and large m.

Split the prime-power factors of C into coprime A≤B with B/A≤S. This is always possible: assign the factors successively to the currently smaller product; the ratio after each step is at most the largest included factor, as seen by comparing the new ratio with both the old ratio and the newly assigned factor. Thus B≤sqrt(CS). This includes C=1 by choosing A=B=1.

Take b=(p+1)B and choose t in [1,p] such that b+tA≡0 mod p; it exists since p∤A. The two distinct positive values u=b+tA and v=b−tA are at most (2p+1)B; exactly one is divisible by p, since their sum 2b is not. Their squares differ by 4btA, a multiple of AB=C. Hence j=su and k=sv collide on **every** sensor, with different requested labels, whenever they fit the interval. Because s²≤p·p^a, one has

    max(j,k) ≤ (2p+1) sqrt(p M S).

For any fixed ε>0, if M≤m^(2−ε) and S is polylogarithmic, the right side is o(m) and both offsets do fit. This contradiction proves the necessary M≥m^(2−o(1)). The fact that they are literal nonnegative offsets, rather than arbitrary CRT classes, is the essential extra point beyond Landau's counting lower bound.

## Translate the required LCM into an exact leading cost

For a modulus bank of cost S, its LCM is at most Landau's function of S, by the lcm-of-a-partition description. The [Landau asymptotic used in the prior budget result](./chord-layer-square-reads-landau-budget.md) gives log M≤(1+o(1))sqrt(S log S). The known upper bound permits attention to S=O((log m)²/log log m), so log S≤(2+o(1))log log m. Combining with log M≥(2−o(1))log m yields the lower constant 2. The matching upper constant uses all primes through (2+o(1))log m, with a vanishing positive slack large enough that their product exceeds m². That combined modulus recovers every exact square in the interval, and the prime sum is (2+o(1))(log m)²/log log m.

This theorem holds at each fixed odd prime, not uniformly when p grows with m. In the [single square-reader minimum](./chord-layer-deep-prime-power-reader-exact-prime-search.md), a large prime avoids the balanced-factor construction because the prime-power cap S is itself large. The [short modular-loss dual](./gilbreath-depth118-modulus-sum-exact-fault-budgets.md) and the [half-dimensional least-prime page bound](./collatz-fixed-page-half-dimensional-sieve-height-surcharge.md) both distinguish sensor budget from the actual physical address. Here the collision is constructed explicitly inside the allowed window. No missing Chan–Pak count follows.
