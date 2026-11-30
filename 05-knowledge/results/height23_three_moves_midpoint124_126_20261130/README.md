# Three tournament moves from 23, and the first crossings at 124 and 126

November 30, 2026. The move identities are all-order. The small-board separation is an exhaustive finite statement, not an exclusion at larger orders or a proof of Chan–Pak.

## 1. Two coordinates, not one complexity number

Track the pair (binomial(n,2),H(T)), where the first coordinate is the number of actual oriented pairs and H is the ordinary directed Hamilton-path count. Adding one vertex at order n contributes n pairs, deleting one at order n loses n−1 pairs, and the inverse of the *same* insertion loses n pairs. An edge reversal changes no pairs in the first coordinate. If counting only free positions relative to a retained Hamilton frame, use binomial(n−1,2) instead; its insertion cost is n−1, because one new arc belongs to the frame. These are structural budgets, not predictions about H.

The [Grinberg–Stanley odd-cycle formula](https://arxiv.org/abs/2307.05569) says that H of an induced subtournament is the sum over vertex-disjoint packs of directed odd simple cycles of 2^(number of cycles), including 1 for the empty pack. Therefore for fixed orientations, alternating insertion/deletion on a set R keeps exactly the cycle packs whose support meets *every* vertex of R (that is, contains R). In particular all mixed vertex-addition differences are nonnegative. Adding one vertex x has the exact law

    H(T+x) − H(T) = 2 Σ_(odd C through x) H((T+x)−V(C)).

For two apices a,b define the interaction
    K=H(T+a+b)−H(T+a)−H(T+b)+H(T).
It is the weighted tally of packs involving both apices. They can have both apices on one odd cycle, or the apices on separate disjoint odd cycles. Also K≥0, regardless of the arcs. Removing one apex removes its one-apex response and this interaction. Applying an edge reversal to this identity accounts for the signed change by two one-apex responses, the core change, and the interaction change. Nonnegative K does not imply its change under an arc reversal is nonnegative.

## 2. One birth from 23, then a hidden neutral step

Use the six-vertex core with zero-based outgoing rows (14,60,56,48,33,1). Its height is 23. A mask b for a new apex records its outgoing neighbors in the old labels; each single-bit difference reverses exactly one physical apex arc. Here is one route, keeping the core and all old arcs fixed:

| Apex mask | 30 | 26 | 27 | 19 | 3 |
|---|---:|---:|---:|---:|---:|
| Height | 105 | 109 | 109 | 121 | 123 |
| Half-insertion gain, split by cycle length 3,5,7 | (17,16,8) | (17,18,8) | (17,18,8) | (18,22,9) | (22,18,10) |

The split means each apex odd cycle is weighted by H of its complement, not merely counted once. In particular **105→109** changes only the length-five contribution along this move. The two 109 positions agree even on the full displayed profile, but mask 27 has a one-flip exit to 121 and mask 26 does not. The fourth corner of the two-bit face on 30,26,27 is mask 31 with height 97; its mixed contrast H(27)−H(26)−H(31)+H(30) is 8. So a neutral-height move is necessary on this route if the next distinct height must be 121, rather than allowing other intervening heights. Deleting the apex at any point returns to 23.

All six-vertex H=23 cores are rigid: an automorphism acting on Hamilton words acts freely, so its order divides 23, and also divides 6!. The exhaustive enumeration has 92 Hamilton-framed realizations, hence four isomorphism classes (two pairs of converses, independently checked). For each framed core the replay uses all 64 apex masks. The heights 105,109,121,123 occur, but **125 and 127 never occur with one insertion**. No smaller core realizes 23 in the same enumeration. This separates absolute height reachability from a local arc response.

## 3. 124 and 126 are exact midpoints, at the next order

An ordinary H is odd, so 124=121+3 and 126=121+5 cannot themselves be heights. They can be the midpoints of two +2 edges, namely 123→125 and 125→127. At order at most seven neither edge occurs anywhere, even without a 23 core. At order eight both occur with an unchanged induced six-vertex H=23 core.

For two apices numbered 6 and 7, record their masks (a,b) in that addition order. The seventh bit of b refers to the 6–7 arc. The single-arc witnesses and their deletion ledgers are:

| Midpoint | Core outgoing rows | Masks (a,b) before → after | H(T+a), before → after | H(T+b) | K, before → after |
|---:|---|---|---|---:|---|
| 124 | (26,52,57,50,32,1) | (50,119) → (54,119) | 59 → 65 | 49 | 38 → 34 |
| 126 | (14,60,56,48,33,1) | (44,125) → (45,125) | 77 → 75 | 37 | 34 → 38 |

Thus the 124 edge crosses because its one-apex gain +6 pays for a loss of 4 in interaction; the 126 edge crosses because a gain of 4 in interaction pays for a one-apex loss of 2. The ordinary count alone hides opposite changes in the deletion ledger. On these particular edges the interaction values are the same pair, read in reverse. A second type of midpoint-124 witness has one-apex change 41→45 and K=56→54, with the other apex at 49.

**Why they do not simply concatenate.** The full eight-vertex fibre over each fixed six-label 23 core has 2^13 choices of the new arcs. With only new-arc reversals, one converse pair of cores permits the 125↔127 crossing and never the 123↔125 crossing; the other pair permits the latter and never the former. Thus no single *fixed* 23 core can support both moves at this order, even if intermediate heights are unrestricted. They do concatenate when changing the core is allowed. Start at the midpoint-126 board before the flip, reverse (3,5) to get 123 and then undo that reversal to get 125; reverse (0,6) to get 127. The opposite corner, reversing both from the 125 board, has height 133, and the 123 board's core has height 25. The cost of moving the core is visible in the four-corner ledger. Nothing here rules out better witnesses at larger orders or with a different maintained guard.

The finite lower bound for the midpoints uses all 2^15 Hamilton-framed seven-vertex boards, including tests of reversals of the frame arcs. There are 125 framed height-125 boards, and none has a neighbor of height 123 or 127. The framing census is complete up to relabeling because every tournament has a Hamilton path. The eight-vertex checks use all 8192 two-apex assignments in each of the four classes, not a search restricted to apex masks close to the examples.

Run node replay.js for the counts, the deletion and directed odd-cycle ledgers, and the complete small-board exclusions.
