# Binary shores with one silent lie: exact cost after a cycle survey

On the [binary-shore probe graph](https://github.com/eliottcassidy2000/math/blob/e51832f1cd1a1198aac4b8989133a05814285f6a/research/hadamard-gilbreath-binary-shore-adaptive-rank-and-noisy-span-cuts.md), assume every span edge is available once, with n bits and m=n+1≥4 vertices including anchor 0. If the first m reads form a Hamilton cycle, exact worst-case recovery with at most one arbitrarily wrong report costs

    m + ceil(log_2 m).

This yields an adaptive upper bound without repeated reads. It does not assert global minimax optimality beyond cycle-first schedules. If no lie is detected, the cycle alone suffices. Contrast [Gauss's exact announced-erasure budget](https://app.slack.com/archives/C0CR5PHT4LR/p1797904410382629), where the fault need not first be located.

## Syndrome and repair

Number vertices in the order of the chosen cycle and orient cycle edges forward. Let y_e be the normalized reported differences, and let S = sum y_e. If S=0, there was no changed answer; integrate the edge differences from the anchor. If S is nonzero, the corrupted edge has already been read and every further report is truthful. Its true read equals y_e−S. For any segment of the cycle joining two vertices, subtract the true endpoint difference (obtained from one chord) from the reported segment sum. The result is S if the bad edge is inside, and 0 if it is outside. One chord is therefore a membership test for a candidate arc.

Use one chord to bisect the cycle into two arcs of lengths floor(m/2) and ceil(m/2), both at least two. The bad edge is now in a proper arc and there is a vertex z outside that arc. Fix such a z. At every subsequent stage choose an interior pivot v of the current arc to bisect its edges, and use the chord from z to v. The corresponding directed segment goes from z to the initial endpoint of the candidate arc, on already cleared edges, then follows its first half to v. Its checksum reads exactly that half. No chosen chord is a cycle edge, since z lies strictly outside the initial live arc and v is always interior to it. No chord repeats: a pivot becomes a boundary or is discarded and never again becomes interior. After ceil(log_2 m) chords at most, repair the one read and integrate. If one tracks binary consistency to discard some candidate edges, that can improve the search on individual transcripts but is unnecessary for the worst-case bound.

## Matching lower bound for any cycle-first schedule

Index the cycle 0→1→...→m−1→0. Give reported difference +1 on 0→1 and zero on all remaining edges. This transcript is compatible with each of m legal tapes: for k=0,...,m−1 take b_i=1 for 1≤i≤k and zero otherwise. For k=0 the lie is on 0→1; for k>0 it is on k→k+1 (indices cyclic). On this nested family each subsequent true chord report has at most two values: for u<v, b_v−b_u is either 0 or −1 if u>0, and 0 or 1 if u=0. Thus its binary decision tree needs depth at least ceil(log_2 m). The lower bound assumes a fixed initial cycle survey; no claim is made for an adaptively chosen cycle.

More generally, without a prescribed cycle, any strategy's all-zero transcript must leave a 2-edge-connected queried graph: a cut of size at most one would allow its indicator tape to counterfeit the transcript. Thus the universal worst-case bracket is m to m+ceil(log_2 m).

## Three source transfers

- [Repeated-prime Gram seams](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/05-knowledge/results/tournament_prime_gram_seams_three_direction_binary_carry_classification_20261210.md): retain the signed seam evolution, rather than an unsigned aggregate. Here the actual syndrome S is subtracted, never replaced by a bit too early.
- [Session 247 marked interfaces](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session247_metagraph_weave_20261110/SYNTHESIS.md): an asymmetric mark exposes a previously invisible edge. Fix the external vertex z to expose the currently unresolved segment with a fresh chord.
- [Cauldron removal game](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/hypotheses/HYP-2189-cauldron-schur-removal-game.md): the first failure and the game after the sacrifice have different rules. A nonzero cycle syndrome spends the only lie, turning localization into noiseless binary search.

This is a finite transport model, not a Gilbreath leading-wall proof.
