# The 100 raw Gilbreath panels have an exact 28-mark mod-15 anchor budget

Continue [the 100 direct raw certificates](https://github.com/eliottcassidy2000/math/blob/a7a1b0fd309ce6b5937756dc7ace335ea437fe70/research/euclid-gilbreath-depth-six-hundred-panels-direct-raw-certificates.md) and [the unanchored wheel frontier](https://github.com/eliottcassidy2000/math/blob/808af3979718b1eb583aa95e26d0a113aea677f3/research/euclid-gilbreath-hundred-panels-unanchored-wheel-admissibility.md). Fix the 100 published finite panels. Retain only their raw half-gap bands and parity plus unit avoidance mod 15 at every indexed prime. Starting unit residues are not given. A paid mark supplies the original indexed residue modulo 15 (one such report is not one bit). We ask to certify the normalized actual apex of each panel, either the correct parity value 0 or 1, or height 2 in the eight named hot panels.

**Exactly 28 shared indexed mod-15 marks** suffice and are necessary for the actual-transcript certificates. This differs from the mod-3 bank, and is not a uniform decoder on hypothetical transcripts, a bit budget, or a leading-edge proof.

First independently run the unit wheel with no paid marks: 74 panels are forced, all cold, and 26 admit an incorrect apex. No count was rejected on a replay-budget cutoff. For each of the 26 enumerate all possible starting phases and each compatible band/parity tape. Every wrong-apex completion gives the set of indices where its residue differs from the actual residue. The necessary and sufficient paid bank meets all such sets: this is the only data that can reject those completions once the mod-15 veto and band constraints are fixed. Enumerating the 26 panels requires only 14,571 phase–tape pairs in total.

Discard supersets and split the 26 panels into components by overlap of raw indices. Independent components cannot share marks. The final three columns below report the number of minimal masks, one optimal set of indexed prime labels, and the total wrong phase–tape pairs before deduplication.

| Last-prime labels in component | Minimal masks | Optimal marks | Wrong tapes |
|---|---:|---|---:|
| 151693 | 1 | 151573 | 2 |
| 185797 | 1 | 185543 | 2 |
| 227363, 227377 | 2 | 227299 | 26 |
| 294821 | 1 | 294551 | 9 |
| 343591 | 1 | 343313 | 16 |
| 361213 | 2 | 360509, 360803 | 99 |
| 407401 | 1 | 407359 | 4 |
| 435817, 435859 | 5 | 435577, 435679, 435731, 435733, 435763 | 276 |
| 610439 | 1 | 609743 | 12 |
| 618991 | 1 | 618619 | 48 |
| 626177 | 1 | 625819 | 10 |
| 790529 | 1 | 790277 | 76 |
| 835453, 835469 | 1 | 834983 | 70 |
| 1053617 | 2 | 1053557, 1053617 | 33 |
| 1083241 | 1 | 1082801 | 24 |
| 1240559 | 1 | 1240511 | 3 |
| 1302017 | 1 | 1301957 | 9 |
| 1446761 | 1 | 1446703 | 96 |
| 1454273 | 1 | 1453939 | 16 |
| 1573207, 1573339 | 1 | 1573037 | 2922 |
| 1909927, 1909951 | 2 | 1909573, 1909837 | 15 |

## Reproduce the optimum

Reproduce the 100 panel addresses via the linked selector (the original filters choose the panels but are not assumptions on alternative completions). Replace its verifier's initial mod-3 state by a loop over r in {1,2,4,7,8,11,13,14}. On half-gap candidate h, update s=(r+2h) mod 15 and reject if s is not in the same unit set. Carry a mismatch bit at the start and each arrival whenever that residue differs from the actual one. Compare each full tape to the actual apex and record the bitset of every disagreeing tape. No absolute endpoint is a constraint; prime labels identify where to query only.

For each component let H be the family of inclusion-minimal mismatch masks. For an empty family the optimum is zero. Otherwise pick a shortest mask A in H. An exact recurrence is
     
    optimum(H) = 1 + min_{i∈A} optimum({B∈H : i∉B}).
     
The recurrence is exhaustive because every feasible bank contains some i in A, and choosing i disposes of exactly the masks containing it. The reduced masks are pairwise disjoint within each component, except for the two intersecting masks in the component ending at 227363 and 227377. Hence these lower bounds also have a disjoint-mask certificate: require one mark per reduced mask in every component except that intersecting pair, which requires one mark total. The recurrence was evaluated by branching on the shortest mask, then separating components and summing. In contrast, [Euclid's ten-anchor result](https://github.com/eliottcassidy2000/math/blob/dab61436280407a9136c53fb773e9015c313f9db/research/euclid-gilbreath-ten-anchors-close-unanchored-wheel.md) first applies larger unanchored prime vetoes and allows a different read catalog. The displayed mark bank attains all of those lower bounds.
## Whole-report erasure obstruction

Even reading every indexed residue once cannot protect the actual transcript against an arbitrary one-report erasure. There are eleven phase–tape witnesses whose only mod-15 disagreement from an actual transcript is at one site. Their disagreement sites form exactly seven labels:

    435679, 435731, 435733, 435763, 790277, 1053617, 1301957.

The first four occur in both panels ending near 435800; the last three occur respectively in panels ending 790529, 1053617 and 1302017. In the last panel the wrong apex can be 6, not just 2. To replay, allow at most one differing mod-15 residue during the same full-wheel recursion and retain every leaf whose integer apex is wrong. This counts modular anchor reports, not erasures of divisibility vetoes themselves.