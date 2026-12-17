# All-error and erasure budgets for the eight-owner quartic alias switch

[Euler's eight-intercept certificate](https://github.com/eliottcassidy2000/math/blob/86a2304ce85261fb83d4eaefa179ea7ddacd3d8e/research/gilbreath-quartic-alias-conflicts-eight-intercept-certificate.md) and [Neményi's exact CRT witness slices](https://github.com/eliottcassidy2000/math/blob/510cb7620451e03079841268b8b9dd3ee1a4552c/research/gilbreath-quartic-eight-core-optimal-intercept-bank.md) give eight disjoint owner sets of 15 physical phases each (intercepts modulo 2145). [Heraclitus's one-error result](https://github.com/eliottcassidy2000/math/blob/80c7bbc6f028db6b8b3d19e1c1ef822a0f5e17e8/research/heraclitus_quartic_alias_switch_minimal_intercept_fault_bank.md) gives 24 fixed or 17 adaptive. Here are the optimal counts for every jointly feasible error/erasure budget.

Let t be the allowed wrong answers, e the allowed visible erasures, with no repeated phase. Put d=2t+e+1. If d≤15, the exact worst-case budgets to decide legal versus illegal are
```
fixed:       8(2t+e+1);
adaptive:   8(t+1)+t+e.
```
There are binom(15,d)^8 unordered minimum fixed banks. If d>15, even the complete phase bank cannot guarantee reliable classification, adaptively or otherwise.

## What the solver actually needs from a phase

Every legal marking passes every phase. A minimally illegal owner marking fails exactly its 15 owner phases. Every illegal marking fails all phases in at least one owner set: it contains a minimal owner conflict or an opposite-request conflict, and each opposite-request conflict fails both associated owners' phases. The last claim uses monotonicity (adding marks cannot rescue a modular checkpoint). It does not assume a common response for general illegal markings on partially informative owner sets. In fact the full downsets of the 15 phases need not all agree.

## Fixed test

The legal empty marking and each minimal owner marking differ only on that owner's 15-phase set. Distinguishing them needs distance d, since e differences can be erased and the remaining at most 2t disagreements shared between the two inputs. All eight owner sets are disjoint, so at least 8d phases are required. Taking any d phases in every owner set suffices because every illegal marking differs from the all-pass legal word on at least one complete block of d. At the optimum there are no extra phases outside these sets. When d>15 the legal word and one minimal owner word admit a common corrupted response even with all phases available; an adaptive transcript can be simulated using that common word.

## Adaptive test

Keep a **global** count of reported failures. Reject as soon as it reaches t+1. Process the owner sets in order, using fresh phases, and retire a set as soon as it has produced t+1 reported passes. Accept after retiring all eight. A truly legal input cannot reach t+1 failures; a truly illegal input has one uniformly failing owner set, which cannot be retired using only t wrong answers. On an accepting path the global failure count is at most t. On a rejecting path the last set has at most t passes. Both budgets are at most 8(t+1)+t+e. No individual owner exhausts its 15 phases: before a decision or retirement it has at most t passes, t failures, and e erasures.

For the matching lower bound, first erase the first e queries, then follow the legal all-pass path. Before this path can accept it must visit every owner set t+1 times; otherwise its minimal illegal marking could pay at most t lies. Pick the owner whose (t+1)st visit is last, at or after query e+8(t+1). For t=0 the required number follows already. For t≥1, change that last answer to failure and thereafter answer failure on queries to that owner and pass elsewhere. Its minimal owner marking has used only its first t lies and answers truthfully thereafter. The empty marking has spent one lie at the divergence and remains feasible through any t−1 additional queries. Thus no decision is possible before t extra queries beyond the last necessary visit. This adversary does not depend on noisy answers having identical truth patterns on different phases.

For example two wrong and three erased reports give 64 fixed or 29 adaptive reads. The comparison is for finite modular checkpoint palettes, not for the prime-counting or Gilbreath wall itself. Structural chart: [guarded reads and active marked constraints](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md).

Archive cues: the [multiplicative Lonely Runner cutoff](https://github.com/eliottcassidy2000/math/commit/5eb65d3e3716ca6a7529093459a542300c2deb61) suggests costing the stopping test rather than the entire orbit; [converse-blind tournament automata](https://github.com/eliottcassidy2000/math/commit/02d31de51e61ced69991bc3d718a8c03fe27d2b2) distinguish a full observation type from its induced fibre; [Hadwiger even-denominator direction banks](https://github.com/eliottcassidy2000/math/commit/00153b1f5708f2b0b51e8f79cfd52baa86217322) retain the prime-specific named tests when a smaller palette is insufficient.
