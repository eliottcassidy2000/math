# Unequal disjoint mixed cuts: exact ground-reallocation deficit

Extend [Cauchy's equal disjoint multisplit theorem](https://github.com/eliottcassidy2000/math/blob/6c15c469b89e33ce5c25202159a5b56e3724d1b4/research/cauchy-gilbreath-equal-disjoint-multisplit-sharp-deficit.md) and [Euler's exact 40-bank census](https://github.com/eliottcassidy2000/math/blob/08b71b21afe9da7abb31d22aae0f03215b7dcb34/research/euler-gilbreath-59-mark-triple-correction-sharp-census.md). Work in the same latent interval observer, not actual primes.

Let u odd ordinary transition sites, ground plus them giving T=u+1, divided into k≥3 nonempty blocks of sizes l_i≥3 summing to u. Each ordinary pair has one contact; ground–ordinary pairs two. Each row buys R=M−δ neutral sites; ground buys b=R−u+1 lifts, at most two per neutral site. The required distance is d=T+R. Require k distinct failing disjoint mixed cuts whose ordinary shores give this full partition; each excludes ground.

Put A_i=(u−l_i+1)(l_i−1)+1, A=max A_i, C_i=A−A_i, C=ΣC_i, B=A−u+1.

**Theorem.** Whenever C≤B,
    δ_min=(k−1)A+ceil((B−C)/2).
This is exact even when all isolating intervals must pass. It holds for unequal block sizes, including even individual sizes as long as u is odd. The common private block size remains A, NOT A_i. The surplus crossing budgets buy ground lifts on the private shores, reducing the needed all-zero region.

## Lower bound, including all choices of R

The bare mixed bill of block i is (u−l_i+2)l_i=T+A_i−1, so R≥A and its neutral crossing allowance is R−A_i. Let z_i count neutral sites lying exclusively on cut i's shore, and w=M−Σz_i. Because cuts are disjoint, w is all-zero region. Each row in i has at least (R−z_i)_+ crossing purchases, and ground at least b−2w. Thus
    Σ crossing ≥ Σ l_i(R−z_i)_+ + b−2w
                 ≥ 2(kR−M+w)+b−2w
                 = (2k−1)R−2δ−u+1.
Since the available sum is kR−ΣA_i,
    2δ ≥ (k−1)R+ΣA_i−u+1
        ≥ (2k−1)A−C−u+1
        = 2(k−1)A+B−C.
No reformulation of the cut membership eliminates this bound. Its right side is increasing in R. The condition C≤B is only for attaining it by the following mechanism.

## Attainment

Set R=A. Give EVERY block i a private bank Y_i of A neutral sites, connected to every one of its l_i rows and to no other ordinary rows. Use g=ceil((B−C)/2) additional zero sites X. Ground purchases C_i lifts on Y_i and B−C lifts on X, each physical site offering at most two. Since C_i≤A, all these allocations exist. Order ground, P1,Y1,X,P2,Y2,...,Pk,Yk, with P_i consecutive ordinary transition sites. Then the marked interval P_i∪Y_i has exactly C_i neutral crossing contacts, so its bill is T+A_i−1+C_i=d−1. Degrees at all transition sites are d.

Any ordinary isolating interval starts with a single bare row and includes only additional consecutive neutral sites. Each private site contributes at least l_j−2≥1 in cut change, even with ground lifts. A zero site contributes nonnegative change. A ground isolating interval cannot reach X before crossing an ordinary transition, so it can include only private neutrals, each contributing l_j−g_j≥1 where g_j≤2 is its ground multiplicity. Complements preserve bill. Thus every isolating cut passes. This constructs the exact bound.

## Integer replay

Ten fixtures: all intervals with one transition or its complement, and all named mixed intervals, checked by accumulating deg(v)−2Σ_(prior w) weight(v,w), including both individual even-size blocks. All isolating minima equal d; every named failed interval equals d−1.

| block sizes | A | C | B | g | δ | K | d | isolating minimum | failed bills |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 3,3,3 | 15 | 0 | 7 | 4 | 34 | 59 | 25 | 25 | 24,24,24 |
| 3,5,5 | 37 | 14 | 25 | 6 | 80 | 131 | 51 | 51 | 50,50,50 |
| 3,5,7 | 55 | 38 | 41 | 2 | 112 | 183 | 71 | 71 | 70,70,70 |
| 3,7,7 | 67 | 36 | 51 | 8 | 142 | 227 | 85 | 85 | 84,84,84 |
| 3,7,9 | 89 | 64 | 71 | 4 | 182 | 291 | 109 | 109 | 108,108,108 |
| 3,9,13 | 157 | 130 | 133 | 2 | 316 | 499 | 183 | 183 | 182,182,182 |
| 5,5,7 | 67 | 28 | 51 | 12 | 146 | 231 | 85 | 85 | 84,84,84 |
| 3,5,5,5,5 | 77 | 34 | 55 | 11 | 319 | 420 | 101 | 101 | 100,100,100,100,100 |
| 4,4,5 | 37 | 12 | 25 | 7 | 81 | 132 | 51 | 51 | 50,50,50 |
| 3,4,4 | 25 | 6 | 15 | 5 | 55 | 92 | 37 | 37 | 36,36,36 |

The striking 3,5,7 example: R=55 with allowances (28,10,0); ground uses 38 lifts in the first two private blocks, just three in two extra zero sites. Deficit112, K183, distance71. By contrast the equal-size mechanism would (incorrectly) reserve 21 extra ground sites.

## Fresh archive lenses

- [Append-only tournament Ferrers score envelope](https://github.com/eliottcassidy2000/math/blob/339ccb2222e54824a55d2804e7744a6400b6da74/research/tournament-append-only-ferrers-majorization-score-envelope.md): a named old-row margin changes which newcomer profiles are possible. The cut allowances C_i are individually named margins, so ground lifts can exploit low-transition shelves without changing the other rows.
- [October circle-port polygon palettes](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/05-knowledge/results/circle_ports_polygon_palettes_20261021/check.py): the phase graph works with distinct physical points and explicit lists; here the two lifts per site and cyclic ordering are likewise essential, not an unordered numerical budget.
- [Gauss's Pollock principal allocation chain](https://github.com/eliottcassidy2000/math/blob/9ad911149ba9c8c1635e1ee8ed0aa4f0a08c95be/05-knowledge/results/gauss_pollock_hall_principal_allocation_chain_20261210.md): saturated cut capacities are consumed before later budgets are assigned. Here the allowances C_i pay ground lifts first; only the leftover ground demand B−C needs free sites.

Beyond C>B the lower bound remains valid but may not be attained by private banks of common A. Overlaps and actual prime realization are separate. No proof of Gilbreath is asserted.
