# One prime-rank anchor repairs the 3109 wheel seam; exact integer defect CA

Extend the [projected dynamic two-anchor certificate at cutoff3203](https://github.com/eliottcassidy2000/math/blob/e49a1084f41e5e998ee520c3395eb2efc74886a6/research/gilbreath-wheel-dynamic-state-coalescence-3203.md). The attempted unanchored P3109 computation stopped at a large projected tensor product; that was a resource guard, not evidence of a failure of the mathematical assertion. We now use one additional *indexed prime anchor* to split the responsible arithmetic block, and obtain a complete finite check.

## 1. Repair exactly the seam creating the large state product

At cutoff3109 the initial two-anchor wheel has 8,533 ambiguity blocks, 20,770 ambiguous prime ranks and 59,849 distinct initial block alternatives. At step8 the projected state join on raw coordinates 1027911..1027974 asks for 2,225,025 products. Its main initial hot block is bounded by prime ranks1027918 and1027930, with 450 candidate local tapes.

For each possible true internal prime anchor, count the number of that block's alternative sequences which agree with the actual prime at that rank. A composite proof could be treated similarly by counting alternatives in which the candidate is absent. Choose a single action with largest local reduction ratio among the implicated blocks. In this case the selected anchor is
  rank1027926, prime15,947,179.
It leaves 60 of the old 450 options in the hot block, a factor 7.5 reduction. The selection is a finite data-dependent witness, not an assertion of an online minimal choice. The two endpoints plus this rank are supplied as true prime anchors.

Recompute earliest/latest chains independently on the two resulting large prime-rank intervals, re-enumerate their exact ambiguity blocks, then run the same projected state solver. Results:
```
wheel cutoff                          3109
additional indexed prime anchors         1
ambiguous labels                     20766
initial blocks                         8533
initial block alternatives            59459
maximum state count                    85285
maximum projected product              85285
maximum unprojected product            103080
state evaluations                     2893104
merges                                  2256
last coalescence depth                    164
remaining nonreference groups               0
```
The earliest reference with this anchor independently has binary row146 and its initial leading wall through164 is 1. All ambiguous labels are far beyond the first164 cells (first possible at647794). Thus every completion of this indexed three-anchor wheel word shares the reference at164, is binary thereafter, and satisfies the complete million-gap finite wall. No height cap or higher row bits are supplied in this model. There is no claim that the added anchor is necessary or that a different unanchored algorithm could not establish P3109.

The anchor differs in role from the raw cap cover: it is chosen to control a *state-space seam*, not to bound an individual gap. Its cost is one additional proved prime at a specific rank.

## 2. The exact integer defect CA after a binary reference

Let a reference row b_i consist of 0/1. Suppose a compatible alternative row has the same parity, so it has a unique nonnegative integer defect coordinate h_i:
  y_i = b_i + 2 h_i.
Both rows evolve by adjacent absolute differences; b evolves by XOR. Put Delta=h_i−h_(i+1), sigma=b_i−b_(i+1). The next defect is exactly
  h' = (|2 Delta + sigma| − |sigma|)/2.
Equivalently:
- if b_i=b_(i+1), then h'=|Delta|;
- if b_i≠b_(i+1), then h'=|Delta| except it is |Delta|−1 when Delta is nonzero and its sign opposes sigma.
When Delta=0 the result is0, as the displayed exact formula says.

Thus after a binary reference reset the nonnegative integer defect is an absolute-difference CA with an extra one-unit erosion on precisely the marked discordant orientation. Its maximum cannot increase. It is the same marked Pascal/parity transport and an integral height register, not an inequality that mixes different candidate completions.

A useful equality condition follows. For H>0 the next defect can equal the existing global maximum H only if one parent defect is H and the other zero, and the direction of the high parent is not opposed by its reference bit. More concretely, if the high parent has reference bit1 and the sibling bit0, the maximum stays at reference phase1; with both reference bits1 it can switch to phase0. If the high parent has reference bit0, it can preserve H only when the sibling reference bit is0, in which case it stays at phase0. A maximal defect path therefore has a monotone phase: phase1 may switch once to0, but phase0 cannot switch back to1 without paying a height unit. It must also meet an actual zero-defect sibling at every step.

This supplies a narrower coalescence target than tracking all integer heights: after a proved reference binary row, eliminate these maximum-defect paths, lower the potential bound by one, and iterate. The parity-only path is an overapproximation because the actual zero-defect sibling condition has to be retained. No claim is made that every such path necessarily dies on the infinite prime tape; an all-zero reference can plainly sustain a pulse. The finite state solver above keeps exactly that missing zero-sibling information at each shared seam.

## 3. Replay

Use the dynamic projected solver in the preceding note, but split the earliest/latest chains at the extra true indexed prime rank1027926 before forming ambiguity blocks. Re-enumerate all candidate subsequences separately between the three anchors. The chosen rank's old block count (450) and new compatible count (60) are computed by retaining exactly the old alternatives that put the named prime at that rank. Update all groups, merging overlapping next child supports and deduplicating exact (interior-next,first,last) records before composing a touching seam. With horizon256 and projected product guard2,000,000 this run reaches zero remaining groups by164. Directly fold the newly anchored earliest candidate sequence to verify binary reset146; check the short leading wall through164. The actual ending word and correct prime indices remain supplied data.

The next direction is an exact optimization of additional ranked anchors or compositeness witnesses chosen only at unresolved arithmetic seam clusters, and a scale-independent bound on maximum-defect paths. Neither the finite anchor repair nor the defect formula proves the infinite conjecture.
