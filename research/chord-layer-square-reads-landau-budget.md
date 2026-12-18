# Several small square reads price a chord layer on the Landau scale

The [deep prime-power optimization](./chord-layer-deep-prime-power-reader-exact-prime-search.md) requires a single read of j² and charges its modulus. Allow a fixed bank of square reads j² mod M_i and charge their **sum** instead. For m=p^e with p odd fixed and e→∞, the optimum is of order (log m)^2 / log log m, with lower and upper leading constants 1/2 and 2 in the bounds below.

Here the labels remain gcd(m,j) for 0≤j≤(m−3)/2. All logs are natural. This differs from a bit-cost model or a requirement to stay entirely in the p-adic register.

CRT makes the bank equivalent to a single square read at M=lcm_i M_i. Define ℓ(M)=Σ_(q^a||M) q^a, over its maximal prime powers. Any bank with lcm M costs at least ℓ(M): splitting each modulus into its prime-power factors can only lower its cost, since the sum of distinct prime-power factors of an integer is at most their product (iterate x+y≤xy for x,y≥2). Then retain only the largest power for each prime. Conversely those maximal prime powers themselves give a bank of cost ℓ(M).

The single-read lower bound from the linked finite-window results gives M≥(1−o(1))m for any admissible M. Landau's function maximizes M subject to ℓ(M)≤C, and [Landau's asymptotic](https://arxiv.org/abs/0803.2160) is log g(C)∼sqrt(C log C). Thus sqrt(C log C) must be at least (1−o(1))log m. Inverting gives C≥(1/2−o(1))(log m)^2/log log m.

## A polylogarithmic upper bound without a large prime read

Take as the bank every prime at most y, where y=(2+o(1))log m is chosen so their product M is strictly greater than m². Such a cutoff exists by the prime number theorem in the form Σ_(q≤y) log q ∼y. Then distinct j,k in the entire window satisfy |j²−k²|<m²<M, so the bank is injective even before computing gcd labels. This direct argument has a larger constant than the bound above: it gives (2+o(1))(log m)^2/log log m, not 1/2. The gap between the constants is real in the proof, and no matching upper bound at 1/2 is asserted here.

One gets the factor-four bracket for free and can now ask the right question: can a highly composite M just above m separate gcd labels without separating all squares as integers? The single-modulus optimum measures M, whereas the cost here measures its prime-power decomposition. The squarefree primorial bank demonstrates that the latter can be polylogarithmic even when the former is asymptotically linear in m.
