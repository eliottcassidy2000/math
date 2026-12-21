# A variable-lookdown last module for the cap-two Gilbreath seam

Keep the first six stages of [Euclid's 10,288-mark schedule](https://github.com/eliottcassidy2000/math/blob/641ba4e38b8158d249cc1e456fc9b1d08024d114/research/euclid-gilbreath-cap-two-leading-seam-wheel-certificate.md) exactly as written. Rebalance only the lookdowns in its final 12,470-half-gap module (cap 36). This gives **10,287 marked height observations**, an exact head of **3,935 half-gaps** instead of 3,971, and **119,367 cap-chain jumps** rather than 119,361. It saves 36 exact gaps and one height mark at the cost of six extra cap-chain jumps. This is a tradeoff and no optimality is asserted. In particular, other schedules buy much shorter heads at a different height-mark cost.

Use the inherited free wheel drop to cap 34 at row 5. At every even cap use the longest zero run of that row's parity tape, as before. At odd caps use the following lengths and interval-sweep counts; only odd targets require a strict source.

| cap | source row | lookdown | marked bits |
| ---: | ---: | ---: | ---: |
| 33 | 17 | 270 | 45 |
| 31 | 300 | 291 | 41 |
| 29 | 603 | 237 | 49 |
| 27 | 852 | 265 | 43 |
| 25 | 1130 | 289 | 39 |
| 23 | 1430 | 231 | 47 |
| 21 | 1674 | 269 | 39 |
| 19 | 1957 | 202 | 51 |
| 17 | 2170 | 214 | 47 |
| 15 | 2399 | 225 | 44 |
| 13 | 2636 | 230 | 42 |
| 11 | 2876 | 196 | 48 |
| 9 | 3083 | 229 | 40 |
| 7 | 3326 | 223 | 40 |
| 5 | 3559 | 191 | 46 |
| 3 | 3761 | 173 | 49 |

The resulting cap-two row is at depth **3,934**, with first strict entry at index **1**. By the [prefix seam](https://github.com/eliottcassidy2000/math/blob/6760f362b31191daa7023cd3113228e42d3a25ec/research/erdos-gilbreath-prefix-strict-seam-cap-two-shorter-direct-head.md), checking 3,935 exact half-gaps is sufficient. Starting from 3 this head ends at **37,159**; direct integer differencing of just this head reaches a binary row at depth 51 and all preceding wall values are 1. The new last cap chain uses 1,490 jumps across the cap-36 segment; every higher chain stays unchanged.

Replay by using the 16 listed odd lengths (rather than uniform 235) in the inherited shell verifier. I generated the marked source bits by exact differentiation through 146 and subsequently via binary row transport for this finite input. The inherited verifier sees the named observations, not a binary-row assertion: every transition invokes only the valid one-level strict condition. Candidate selection used a bounded search; neither its breadth nor the computed actual binary row is a hypothesis of the certificate. The original shared first-stage deduction applies unchanged, leaving 710 marks instead of 711 in the final module. This uses the same observed parity tape and indexed prime-cap premises as the parent schedule, not a proof of their infinite analogues.

The [trusted-anchor optimizer](https://github.com/eliottcassidy2000/math/blob/50aa69615dbe6003be63637025451e4061f99476/research/weil-gilbreath-lexicographic-trusted-prime-cap-witnesses.md) is a related interval path optimization but its cost concerns prime witnesses, not these height marks. A finite state (current cap, current row) also suffices for an exact last-module optimization over any specified admissible menu of odd lookdowns: edges carry the locally optimal interval-stabbing cost and every even-cap edge is forced by parity. One should keep the seam head and cap-cover jumps as separate costs, rather than simply minimizing the global binary depth.
