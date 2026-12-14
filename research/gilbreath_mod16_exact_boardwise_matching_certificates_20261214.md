# The mod-16 wall's minimum individual-sign certificate is a matching

The [joint mod-16 ledger](https://github.com/eliottcassidy2000/math/blob/839c28ac6f3d65d9ca059fccc872d100f338e4ca/research/gilbreath_dyadic_wall_mod_sixteen_joint_gate_certificates_20261214.md) reduced certification to a vertex cover and surviving linear terms, and noted bipartiteness for two selected layers. In fact, for the **full cone, any collection of named source registers, and every fixed comparison board**, the remaining graph is always bipartite once the compulsory reads are taken out. This is the individual-coordinate model, not the distinct [adaptive XOR-query rank](https://github.com/eliottcassidy2000/abstract-structures/blob/561dc5233617a7a8c7e4f05e04e6f1e14c465c42/cards/marked-ray-escape/gilbreath-mod16-top-bit-quadratic-query-rank.md).

## Exact formula

After subtracting the known flat vector and dividing by 4, let the mod-4 output be

    f(x) = −Σ_g L_g x_g + 2 Σ_{g<h} Q_gh x_g x_h.

Here x_g is the marked sign bit, L_g is a vector modulo 4, and Q_gh a vector modulo 2. The earlier [ordered-path expansion](https://github.com/eliottcassidy2000/math/blob/41e3b09cd2e18a6e099e16e5329e9fcd5d33ff88/research/gilbreath_dyadic_coexisting_gate_interactions_erase_integral_defect_20261214.md) gives, for g=(a,j), h=(b,k), a<b,

    P_g = binom(a,j) mod 2,
    S_g = (source-suffix sum from g for each register) mod 2,
    L_g mod 2 = P_g S_g,
    Q_gh = P_g · [binom(b−a,k−j) mod 2] · S_h.

For the named board x set D_g(x)=−L_g+2Σ_{h≠g} Q_gh x_h modulo 4. Let F(x) be the vertices where this vector is nonzero. Make H(x) by taking the nonzero-Q edges on the gates outside F(x). Then

    minimum certificate size at x = |F(x)| + maximum matching size of H(x).

Here a certificate fixes named individual bits at their values on x and proves the same output on *every* frozen board extending those bits. This is offline certificate size, not the number of queries to discover an unknown board. With per-gate nonnegative weights, use the cost of F plus a minimum weighted bipartite vertex cover, equivalently a source-sink cut: join source to left and right to sink using vertex costs and put capacity greater than the sum of costs on each left-to-right interaction edge.

## Proof

If a gate is not fixed, toggling it alone at x cannot change the value, so every member of F is compulsory. A nonzero interaction edge cannot have both gates unfixed: the alternating four-corner difference at those independent bits equals 2Q, which is nonzero. Conversely, if all compulsory gates are fixed and the unfixed gates are independent, there is no remaining quadratic term. The remaining linear coefficient of any unfixed gate equals D_g(x), because an unfixed neighbor would make a forbidden edge. Thus it is zero. The exact problem is F plus a minimum cover on H.

If both P_g=1 and S_g≠0, then D_g(x) is already nonzero mod 2; no board-dependent terms can change that. Remove all such gates when removing F. Every surviving directed interaction must now go from P=1,S=0 to P=0,S≠0: its earlier endpoint needs nonzero prefix parity and its later endpoint needs nonzero suffix vector. These sides are genuinely disjoint, for an arbitrary number of registered source intervals. This is also why passing to the highest bit alone before the proof is unsafe: carries from the low bit add the extra clique in the XOR-query problem. By [Kőnig's matching-cover theorem](https://arxiv.org/abs/2009.03780), the minimum unweighted cover equals the largest matching. Equivalently, from a maximum matching follow alternating paths starting at unmatched left vertices; take the unreachable left and reachable right vertices. A matched edge supplies one vertex to the cover and no augmenting path reaches an unmatched right vertex. This meets the matching lower bound.

## Actual-prime readbacks

Replay the four consecutive-prime packets in the source note by trial division, recover every actual comparison (all are strict), and compute L and Q by the displayed Pascal rules. The first two packets use the whole source; the last two use index 3 only (same full source size 6). Results:

| First prime | Depth | Compulsory bits | Surviving matching | Minimum read |
| ---: | ---: | ---: | ---: | ---: |
| 5717 | 3 | 4 | 0 | 4 |
| 7741 | 3 | 4 | 0 | 4 |
| 941023 | 7 | 12 | 2 | 14 |
| 6037639 | 7 | 14 | 1 | 15 |

For the first pair the compulsory set is {(0,0),(1,0),(1,1),(2,2)}. The root (0,0) was individually invisible at the flat reference, but is compulsory on both actual boards; its values differ. The 941023 residual edges are (1,0)–(4,1), (1,0)–(4,2), (3,0)–(4,1), (3,2)–(4,2); for 6037639 the sole residual edge is (3,0)–(4,1). The flat reference for both marked depth-seven packets instead has 11 compulsory bits and matching size 3, so a flat-board count need not predict where the actual certificate spends its reads.

Finite replay also compared the formula against exhaustive certificates on 4,736 board-and-register instances through depth three (64 banks per depth with 1–3 source vectors). This is a certificate in the frozen-sign model even when x is a genuine prime board; it does not assert that all unqueried sign settings are realized by consecutive primes, nor does it bound the absolute integer apex or protect the fixed left edge.
