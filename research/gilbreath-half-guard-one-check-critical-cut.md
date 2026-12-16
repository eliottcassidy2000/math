# One fresh read at the critical cut for guard pass/fail

The [anchored 27/127 cycle result](https://github.com/eliottcassidy2000/math/blob/1bdd191ffb090d64185f8e4fbedc0029d735339e/research/gilbreath-two-span-guard-cycle-optimal-chords.md#adaptive-repair-two-known-guards-shorten-the-search) for one bad report extends to arbitrary report graphs and more than one bad report. This is about pass/fail only.

For a supplied odd-wall fold tape with first wall height 1, the half-unit guard has g_0=g_1=1 and all g_t≥1. The wall has stayed 1 exactly when the guard is constant. A base report on a directed edge i→j is g_j−g_i. Contract the two known depths into a root in the report graph. Allow f≥1 arbitrary wrong reports and s marked erasures **in total**, including the fresh report. Suppose every root-separating cut in the base multigraph has size at least 2f+s. One fresh adaptive exact-reading query, subject to that same total fault budget, always decides pass/fail. The query may repeat a previously read pair independently; if repetitions are prohibited the conclusion applies provided the chosen direct comparison to a known guard is available as a fresh pair. When the minimum cut is exactly 2f+s, the one-read bound is sharp in the unrestricted tape model.

## Decoder

Drop the marked erasures and let r be the number of nonzero reported values still present.

* If r>f, the guard was nonconstant: all those values would have to be wrong on an all-ones guard.
* If r<f, the guard was constant. A nonconstant guard has a nonempty positive-excess shore, whose crossing edges all have true nonzero values. The surviving cut still has at least 2f edges, of which at least f would report nonzero.
* If r=f, choose any nonzero report and its signed *higher* endpoint. Read that endpoint's guard directly against a known root depth. Under a constant guard, the f nonzero reports already consumed the entire error budget. Under a nonconstant guard, all f observed nonzeros are true and all f errors turned true nonzeros to zero; otherwise at least f+1 observations would have been nonzero. The chosen endpoint therefore has true value greater than 1. Moreover, the ambiguous case requires that the entire base erasure budget has been used: if fewer than s reports were erased, a nonconstant guard would leave at least 2f+1 true nonzero reports before wrong answers. If fewer than s erasures were marked, no fresh read is necessary; return constant. Otherwise the fresh report can be neither wrong nor erased in either case.

Thus no sign inference about the size of a bad report is made until the accounting forces that sign to be honest in the failure case.

## Sharpness on integer fold tapes

Use a minimum cut and set g_t=5 on its nonroot shore, 1 elsewhere. The all-ones tape and this second guard differ on exactly the cut. The transition pairs 1→1, 1↔5, and 5→5 come from odd wall heights 1, 3, and 5 respectively. These heights are realizable as the left edge of a nonnegative integer tape: integrate each child row by positive increments back from the desired leftmost entry. A row starts odd and then stays even, since the child likewise has an odd first entry and even remaining entries. The initial two guard values are 1 because the root was not moved.

Erase s crossing edges and use f of the remaining 2f crossing answers from each tape. The same base observations then have at most f wrong reports for either tape. This forces at least one fresh query. In particular the usual unassisted exact cut threshold 2f+s+1 can be reduced by precisely one at the critical boundary with this adaptive pass/fail check. No claim is made for smaller cuts or for reconstructing every wall height.

This detects a failure on a supplied tape. It does not bound the prime wall.
