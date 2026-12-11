# Rule 30's second-image grammar and blind gaps 11, 53, 89

2026-12-11. [Euler's ternary compression](https://app.slack.com/archives/C0CR5PHT4LR/p1796979361893649) cuts the backward-column graph from 4^t to 3^t states. One more exact image cut drops the recurrent search to O(2.521380^t) starts. At time 15 it gives a minimum witness for gap 53; at time 18 it gives minimum witnesses for gaps **11 and 89**. In particular the small odd gap 11, which no earlier finite sweep found, has a periodic obstruction.

## Second image is a local cyclic grammar

In ternary coordinates encode (R,D) with D=C XOR ror(R) and R subset D by trits 0,1,2 for 00,01,11, placed from bit 0 upward. The second image of the original backward map (one application to the ternary graph) is exactly the **cyclic words avoiding 10 and 121**. Cyclic means the forbidden factors may wrap.

Indeed a further predecessor (R,S) needs R OR S=D and S subset R XOR ror(S). A trit 0 forces S_i=0; a trit 1 forces S_i=1 and S_(i+1)=1; a trit 2 permits either value but S_i=1 forces S_(i+1)=0. Thus 10 and 121 are impossible. Conversely take S_i=1 on the trit-1 sites and on trit-2 sites immediately after a trit 1, and 0 elsewhere. Avoidance of those two factors checks all the implications. This successor-invariant set contains every cycle, with no omitted spatial period.

The prefix automaton has states empty,1,12 and adjacency matrix

    2 1 0
    0 1 1
    2 0 0

(states are the longest suffix that prefixes a forbidden word). Each circular word has exactly one corresponding closed state sequence, since the state is fixed by the last two letters. Thus the candidate count is trace(A^t), with Perron root 2.521379706804567... of x^3-3x^2+2x-2. At time 18 this is 16,962,449 starts instead of 387,420,489 ternary starts, or 68,719,476,736 quaternary starts. At time 17 it is 6,727,447. Enumerating all 3^t words for 1<=t<=12 independently agrees with the explicit image of the ternary graph.

Implementation: generate the cyclic grammar by DFS on the trits, checking the two wrap constraints for 121 and the one for 10 at leaves. The transition remains Euler's (R,D)->(C,C OR R) with C=D XOR ror(R). A two-half lookup converts binary masks to ternary IDs or back. Traverse from each generated word, marking gray then black with two bits per ternary ID. Compare two endpoints of every cycle phase when testing a gap; each bucket needs only one representative full interior for existence of a differing pair. Independent cycle totals at times 15,16,17,18 were respectively 33,31,25,20, with 5,100,8,055,11,699,26,667 recurrent states.

## Explicit minimum witnesses and their residue families

Start adjacent column words (C,R) at sites (0,1), time zero in bit zero, and iterate left by (ror(C) XOR (C OR R), C).

| gap | time | two starting pairs | tape length |
|--:|--:|---|--:|
| 53 | 15 | (11889,13406), (11889,2977) | 795 |
| 11 | 18 | (90801,112798), (90801,81116) | 8370 |
| 89 | 18 | (204687,117493), (204687,125669) | 8370 |

At gap 53 equality sites are exactly 0 modulo 53. All phases disagree at site 1 except phase 14, which disagrees at site 2. At gap 11 equality sites are exactly {0,11,214,303,369} mod 930. First discrepancy sites over its 18 phases are

    2,1,2,2,2,2,1,4,3,2,1,2,2,2,2,1,4,3.

At gap 89 the matching sites are the translate {0,89,155,716,727} mod 930; its first discrepancies are

    2,3,2,2,1,3,3,2,3,2,3,2,2,1,3,3,2,3.

Differences of the mod-930 equality set give every positive gap with residues 0 or plus/minus one of

    11, 66, 89, 155, 203, 214, 292, 303, 358, 369.

Indeed aligned endpoints at those residues agree, and there is some differing column inside since the equality residues are isolated. If all interior bits matched at one tick, equal fixed boundary streams and deterministic evolution would propagate equality to all future ticks, contradicting time periodicity. This proves all-tick ambiguity also for shifts and added periods.

Minimality for these specific gaps: the quaternary traversal exhausted periods <=14 with no disagreement at any of 11,53,89. The ternary traversal at 15 finds 53 and no 11 or 89, and finds neither of the latter at 16. The second-image traversal at 17 finds neither; the displayed 18 witnesses therefore certify the minimum. These are three new certificates, not the full through-18 residue union. The usual backward-cone truncation gives arbitrarily long finite-seed ambiguity, not an obstruction to the extra parity probe.

Archive prompts: [triangle-join grammar](https://github.com/eliottcassidy2000/math/blob/0b05a274f146192e3fd8d5014d964771d14768a1/05-knowledge/results/chan_pak_triangle_join_grammar_coprime_three_sparse_20261210.md) suggested strengthening a first alphabet by checking every allowed local continuation; [decoded recoloring Hilbert series](https://github.com/eliottcassidy2000/math/blob/6186bb5767bccd441cac5915d58c13419a2ad10d/05-knowledge/results/tournament_recoloring_all_geometric_hilbert_series_no_collision_gap_20261210.md) suggested counting the surviving register rather than relabeling it; [A000568 verified frontier](https://github.com/eliottcassidy2000/math/blob/be4577c63be44e0357ea441780b008bb9203324c/05-knowledge/results/hardy_a000568_verified_frontier_20261211.md) suggested retaining both the chart and the extra phase information that the unmarked tape discards.

## The third image needs unbounded forbidden words

The second image is a finite list of forbidden factors; the [third image automaton](shannon_rule30_third_image_ternary_automaton_20261211.md) cannot be replaced by any such finite list. More concretely, a cyclic word with exactly one trit 1 and every other trit 2 is in the third image if and only if the number of trit-2 sites is even.

To see this, a witness to membership in the third image uses a right-column word S with predecessor trit word v in the second image. A target trit 1 forces S_i=S_(i+1)=1. Along a run of target trit 2, S_i=1 forces S_(i+1)=0. Moreover two zeros followed by a one among these S-bits creates predecessor trits 10: at the first zero the next bit is zero and the predecessor trit is 1; at the second zero the next bit is one and its predecessor trit is 0. Hence between the two forced ones on the two ends of a run of trit 2, the S-bits must alternate. The run length must be even. Conversely for an even run choose that alternation; the predecessor word consists exclusively of 2 and 0 (including 2 at the lone target 1), so it avoids both second-image obstructions.

The forbidden linear patterns 1 2^(2a+1) 1 themselves have arbitrarily long minimal length. The same run argument excludes them in any third-image target. Every proper factor contains at most one trit 1 and occurs in a sufficiently long admitted cyclic word with just one trit 1. Thus no bounded window can test exact third-image membership. Shannon's Boolean-relation automaton retains information fundamentally absent from any fixed forbidden-window test.
