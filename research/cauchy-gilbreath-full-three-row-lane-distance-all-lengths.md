# The three-row physical distance has an exact lane-length law

The [eight-phase ladder](https://github.com/eliottcassidy2000/math/blob/3e1807c606c22fa7516fcbdd119090911dbcfd0d/research/hardy-gilbreath-three-row-fixed-distance-ladder-through-eight.md) reports a full-bank distance ceiling of 11 for the actual length-15 lane. For every even phase period h≥8 the entire first-three-row bank has this exact distance law. With base lane length L=qh+r≥h, 0≤r<h, use *every* cell of the initial row and the next two rows. On the full even-parity phase model its minimum distance is

| Remainder r | Minimum distance |
|---|---:|
| 0 | 8q−3 |
| 1 | 8q−1 |
| 2 through h−2 | 8q |
| h−1 | 8q+3 |

Thus for every even period ≥8 the first three rows already correct two lies as soon as L=h (distance five), but remain below distance eight until L=h+2. For L=2h−1 the ceiling is exactly eleven independently of period. This is the *full-bank capability*, not a minimum-cardinality bank at a given distance.

## Circle cut proof

Let S be a nonempty even set of flipped phases, cyclically indexed 0,…,h−1. The first row counts singleton memberships, the next counts distance-one cut edges, and the third counts distance-two cut edges, since (1+E)^2=1+E² on parity. In q complete periods of each kind, the distance is q times

    |S| + cut_1(S) + cut_2(S).

For every proper even S, cut_1+cut_2≥6. Indeed, in the circular transition word e_i=1[i∈S] XOR 1[i+1∈S], the number of ones is cut_1 and the number of transitions is cut_2. If cut_1≥6 we are done. If it is four, e is nonconstant and has at least two transitions. If it is two, neither the S interval nor its complement has length one, and the two isolated transition positions give four transitions in e. Thus the uniform score is ≥8, with equality at a pair of circularly adjacent phases (also at a separation-two pair). For the full S, the uniform score is h≥8.

For r=0 the physical bank omits exactly three checks from the q-complete bank: the final distance-one edge and the final two distance-two edges. The tail pair S={h−2,h−1} crosses all three, so the lower bound 8q−3 is attained. For r=1 there is one additional singleton at phase 0, no extra distance-one edge, and the final distance-two edge is missing. The same tail pair misses the bonus and crosses the omitted edge, giving 8q−1.

For 2≤r≤h−2 the physical bank contains all q complete periods. None of the extra singleton or edge checks reaches the tail pair, so 8q is attained. For r=h−1 the extra checks consist of all singletons except h−1, every edge of the path 0–1–…–(h−2), and the distance-two edges on that path. A pair not containing h−1 gets two singleton checks and at least one path edge. A pair containing h−1 gets one singleton, at least one path edge, and at least one distance-two edge (both parity paths have length at least two). Larger S gets at least three singleton checks automatically. Thus the bonus is ≥3. The tail pair gets exactly three and has uniform score 8.

For L=h−1 the distance is 3 by the same bonus argument applied with q=0. Below h−1 two unobserved phases can flip together without changing any physical report. In particular the exact first-three-row lane-length threshold for two lies is h, compared to 2h−1 for the corresponding [two-row result](https://github.com/eliottcassidy2000/math/blob/cf2b021ffde928047ca2d1f60a9f1189e5d0f066/research/euler-gilbreath-two-row-two-lie-exact-lane-length.md). At h=8, L=15, the tail pair {6,7} (or the pair across the seam {0,7}) gives the known ceiling 11. None of this extends the leading-wall conjecture; it only quantifies physical parity redundancy when the full even fibre is promised.
