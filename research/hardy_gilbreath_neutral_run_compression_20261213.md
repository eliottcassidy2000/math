# Neutral-run compression for a capped Gilbreath strip

[Sharp cooling budgets](https://github.com/eliottcassidy2000/math/commit/48e7ab57c2d4e3fdaa0a418400bc4c0e658b0ca4) price boundary ones, not elapsed time. The zero ticks cannot simply be erased, but their runs have uniformly bounded equivalent representatives. This uses the integer absolute-difference dynamics, not only the [already-binary Pascal clock](https://github.com/eliottcassidy2000/math/commit/27122652d0329f3eefaabfe135035b8915b92f1f).

**Periodic drive lemma.** For r columns at cap H, an integer boundary in [0,H] periodic of period P produces an eventual full-strip period dividing P·2^r, with preperiod at most HP(2^r−1). The period need not be least. In particular, for the zero boundary column 1 is already constant, so the improved period bound is 2^(r−1) and the preperiod bound is H(2^(r−1)−1).

To prove it, suppose the prefix of columns is periodic starting at time T with period L. Over those L ticks the next column applies a fixed composition of folds h↦|h−y|, a 1-Lipschitz map of the finite chain 0,…,H to itself. Its orbit enters a cycle within H such blocks. On that cycle it is an isometry: one full round returns every distance to its original value, so no intermediate distance can shrink. A finite subset of the line has at most two isometries, identity and reflection, as fixed by the image of its minimum. Thus after at most HL more ticks the longer prefix is periodic with period dividing 2L. Induct and sum the delays.

**Consequence for an exact max-plus or control replay.** Replace any uninterrupted zero run, from any actual starting state, by one of length at most
```
(H+1)(2^(r−1)−1).
```
If it already fits, do nothing. Otherwise, past the transient replace its length by the congruent phase of the eventual orbit in the first full period. The entire strip state at the next nonzero input is identical, and no ones were removed. For cap 5, width 4 this means at most 42 zero ticks per run suffice in an exact comparison. The bound controls the search representation, not the sharp one-budget and not the least period.

Replayed all 38,100 initial states and binary periodic boundary words for caps 1–4, widths 1–4, and prescribed periods 1–4, measuring the joint driver-phase/strip cycle. All obeyed the stated preperiod and period bounds. A long-lived periodic driver on the actual prime row has not been inferred.
