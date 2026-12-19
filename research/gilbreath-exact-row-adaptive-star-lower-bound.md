# A three-arm star proves the five-check Gilbreath lower bound

[Shannon's full minimax replay](https://github.com/eliottcassidy2000/math/blob/cab0e39eda1ad7574945208e1379efa76aeb845c/research/shannon-gilbreath-frontier-two-wrong-reads-ten-checks.md) proves five adaptive extra checks with two possible wrong reports. The following explains why five already follows from the **exact reference-row transcript**, without running the minimax search. It also gives an explicit optimal decision tree for that transcript. Scope: trusted span 292, full wheel (or any wheel retaining the same reference/rival census at row distance at most two), two target tapes treated as one class.

If the entire supplied third row is correct relative to the reference W, the only other possible tapes are the five distance-two rivals. They have spent both errors, while the targets have spent none. The five split into A (single prefix move 60→58, both phases), B (three-position move 88,96,100→82,88,96), and C (single move 282→288, both phases). These are the [same three families used in the one-error bank](https://github.com/eliottcassidy2000/math/blob/3962ee37d94ff31e7c4faf0d90deac30d8f9b4ed/research/gilbreath-frontier-adaptive-lie-repair-two-reads.md).

## General star lemma

Suppose a fixed target has e lies left and one rival per arm has no lies left. Each rival differs from that target on a distinct, pairwise disjoint set of physical addresses. For k arms, every correct decision policy has worst-case depth at least k+e. On the path of target answers it must touch every arm. At its first read of the last new arm, switch to that rival's answer and keep giving it thereafter. Earlier answers are consistent with this rival because none touched its support. The target is still possible until at least e+1 disagreements have been witnessed. The branch therefore needs at least k+e reads. Conversely if each arm has at least e+1 usable distinguishing reads, querying one per arm until a disagreement appears, then finishing on just that arm, meets the lower bound.

Here take one natural rival from each family relative to the original target; the physical difference supports are disjoint even allowing any gap cell, first or second difference cell, or prefix report, as in Shannon's fixed-bank argument. Hence k=3 and e=2 give the lower bound for the **full adaptive problem**. This does not require that the second hard starting transcript reduce to a star.

## The exact-row tree, including both target tapes

Check one sentinel from each family in any order:
```
family    sentinel prefix    if it fires, finish on
A         60                 gaps 11 and 12 (zero-based)
B         88                 prefixes 96 and 100
C         282                gaps 44 and 45 (zero-based)
```
Both targets agree on every displayed read. Each sentinel is changed precisely in its own rival family. Once it differs from the reference, every other rival is impossible, since none of them can spend another lie. The two finishing reads differ from the reference on every member of the triggered family. If the observed answers still match a surviving rival, the target now has three mismatches and must be rejected. Otherwise that rival family is gone. If no sentinel differs, all rivals are gone. The worst case is two target-matching sentinels followed by the last sentinel firing and two finishing reads, exactly five.

This explains why the extra cost is not three checks for three arms or the fixed sum of the budgets: until the first lie location is named, the target's remaining budget is pooled. Compare the [tournament cut bank](https://github.com/eliottcassidy2000/math/blob/11c725c492e47afac5881d026a0d1435eb1d56e9/research/tournament-deterministic-n-xor-bank-trace-alias-atlas.md), where a marked difference names an isolated alias before repair, and the [no-early-return bank scheduling correction](https://github.com/eliottcassidy2000/math/blob/c8c4ae32586a4c16e9b75e3a6c8ebb78eef553ec/research/gilbreath-bridge-precedence-needs-no-early-return.md), where retaining an intermediate state changes which continuations are legal. This is finite readout geometry, not prime adjacency.
