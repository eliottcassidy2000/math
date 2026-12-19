# The eight quiet left-permutive rules and Rule 30's Gilbreath source cone

This is a complete single-seed comparison within the eight binary radius-one rules with a quiescent zero state and a permutive left input. It complements, rather than repeats, the full 256-rule census. All three [prizes](https://rule30prize.org/) concern the center column of Rule 30, not its moving edge.

Write f(L,C,R)=L⊕g(C,R), with g(0,0)=0. In the moving right-edge frame x_j(t)=u(t,t−j), the new bit is x_j⊕g(x_{j−1},x_{j−2}), with negative subscripts zero. The start is x_0=1, x_j=0 for j>0. Consequently every width-j prefix is a permutation orbit and its period is a power of two: going from depth j−1 to j, one full old orbit either fixes or flips the next bit, so the period stays put or doubles. This is a marked-prefix statement, not a result about the fixed center.

| Rule | g | Exact seed-orbit comparison | Center for t≥2 |
|---|---|---|---|
| 240 | 0 | Only the moving front | 0 |
| 120 | CR | Only the moving front | 0 |
| 180 | C(1⊕R) | Only x_0 and x_1; x_1=t mod 2 | 0 |
| 90 | R | Polynomial row (1+z²)^t in the front frame | 0 |
| 210 | R(1⊕C) | Exactly Rule 90 on this seed: only even depths are occupied, so CR=0 | 0 |
| 60 | C | Polynomial row (1+z)^t | 1 |
| 150 | C⊕R | Polynomial row (1+z+z²)^t | 1 |
| 30 | C∨R | Rule 90 plus the live source C(1⊕R) | Not determined |

For 180, the occupied support stays in {0,1} because at depth 2 the R input is constantly 1, and all deeper C inputs vanish. At depth j=t, Rule 90's center is zero at positive times: odd t is off-parity, and the central binomial coefficient for even positive t is even. Rule 150's center is one, by swapping z^0 and z² in every factor of its polynomial; only the all-z selection is fixed. For 60 and 150 the first change from the initial prefix at time 2^k occurs at depth 2^k, and for 90/210 at depth 2^(k+1), by the Frobenius identity in F_2[z]. There is no such argument for 30 because the live source cannot be discarded.

## The exact source cone, including the Gilbreath grid

Let D be the Rule 90 shift operator with (Dv)(i)=v(i−1)⊕v(i+1). Define S(t,i)=u(t,i)(1⊕u(t,i+1)), the indicator of a 10 pair in the actual Rule 30 row. Since u(t+1)=Du(t)⊕S(t), iteration gives
    u(T,0) = xor_{t=0}^{T−1} xor_{j subset-of-bits of T−1−t}
                      S(t, 2j−(T−1−t))       (T>0).
Indeed the free Rule 90 contribution at the center is zero; the surviving positions are exactly the odd coefficients of (1+z)^m for m=T−1−t, by binary factorization. The query locations in this formula do not depend on the unknown source values. There are exactly 3^k at T=2^k, since the m digits independently choose either (m_bit,j_bit)=(0,0),(1,0),(1,1). Zero padding or known zeros can only reduce the number of live queries. This is not a computation-time result: learning those S values on the actual orbit still costs work.

For any ordered integer half-gap tape, taking absolute differences and then reducing mod 2 yields XOR of adjacent bits. If a difference-triangle bit is at depth t and column i, place it at Rule 90 coordinate 2i+t. The two parents sit at the neighboring coordinates on the previous row. Hence the exact same binary stencil is a Gilbreath parity computation after a shear. The distinction is that Gilbreath uses an *unforced* parity layer, while the Rule 30 center reads the parity of endogenous 10 sources over those layers. Higher Gilbreath heights and the prime-2 leading-one wall do not follow from parity.

### A smaller query set and an equivalent boundary statistic

Across the triangle one can use Rule 150 instead of Rule 90, trading a larger stencil for the simpler source CR: u(t+1)=(L⊕C⊕R)u(t)⊕CR. Its positive-time free center is 1 rather than 0. Thus the Rule 90 and Rule 150 weighted source parities differ by 1 for every positive time, a direct exact transfer between the two signed ways of handling the missing nonlinear bit. The Rule 90 identity gives a concrete target for the density prize: estimate signed expectations of the parity of the 10-pair count on these moving Lucas cones along the single deterministic orbit. Global density of 10 pairs, or independent random rows, is not that estimate.

Archive paths: [Rule 30 across-fold seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) (retain the neighboring pair); [Zeckendorf guarded address](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md) (here each ternary digit is an unconstrained Lucas pair, not a nonadjacent Fibonacci digit); [deep periods vs finite return](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md) (fixed prefix vs expanding cone). The official [formal equivalent catalog](https://github.com/WolframInstitute/Rule30PrizeKit/blob/main/equivalents/CATALOG.md) has diagonal recovery and aperiodicity background. No prize is resolved by this calculation.
