# Fixed span and an ordered residue chart do not preserve the 248-gap cutoff

In the [re-sieved 248-gap fixture](https://github.com/eliottcassidy2000/math/blob/aeed785921320371fe9b6070b93eb4a44b40b795/research/gilbreath-248-shared-raw-gap-cold-reset-and-stepped-guard.md), let k be the right endpoint's prime index. Keep the endpoints and total span of the plate fixed. Increase the gap ending at k by d>0 and decrease exactly one other gap (ending at k+j) by d; require d a multiple of 12 and all gaps positive. Every moved prime label changes by the same ±d, so its old residue mod 12 stays intact. Check the same 143 positive-depth cells and in-strip baseline at cap four.

**Exactly three compensated increases pass:**

| Earlier gap endpoint j | Old gap | Transfer d | New endpoint gap | New depth-235 boundary toll |
|---:|---:|---:|---:|---:|
| −43 | 36 | 12 | 260 | 280 |
| −9 | 22 | 12 | 260 | 372 |
| −2 | 14 | 12 | 260 | 264 |

Keeping the old flank instead makes G=260 fail in 26 tested cells. For the smallest support, moving exactly two labels lifts the toll from 252 to 264 and the full guard passes. **A single mod-five check rejects all three repairs:** in each of the only successful shifts the label at k−2 becomes 191912755, divisible by 5. None of these three perturbed words is an actual prime word. This proves that span, ordered mod-12 residues and the cap test alone do not force the old cutoff in this model; the additional mod-five exclusion at the one named port does. No assertion is made for edits involving three or more raw gaps, or for a universal prime bound.

## Exhausting the unbounded design space

The depth-235 cell ending at k depends on exactly the 234 predecessor gaps and G. When the compensator is to the right, or farther than 234 predecessors to the left, this cone remains exactly the old one. Its fixed toll is 252. For every allowed positive d, G≥260, so the cell height is G−252≥8 and the guard fails. Thus only −234≤j≤−1 can work. There the positivity of each original gap gives a finite list of 228 choices. The [standalone replay](https://github.com/eliottcassidy2000/math/blob/277e416ffe8b1d987bccc5c3dec501acdef5e169/research/replays/gilbreath_248_fixed_span_compensated_gap.js) sieves the original consecutive primes and exhausts this list.

There is also a separate *unbalanced* warning on the right gap. Freeze everything else and vary G only over positive multiples of four. If the gap at +1 is changed from 16 to 10 (congruent mod 6), the safe G are exactly 4,8,…,212 together with 252 and 256. At G=248 precisely the height at (+66,179) fails; increasing G to 252 repairs it. Choosing +1 gap 34 or 40 instead makes every G from 4 to 256 safe in steps of four. No choice of this right gap can make G≥260 safe because it never enters the k-ending boundary cone. Thus nonmonotonicity and repair persist even in a two-coordinate strip, not merely in independently assigned folded heights.

Compare the [wheel/span upper-bound method](https://github.com/eliottcassidy2000/each-problem/blob/631fe9e9196e2626e71b609d116743bfcb899e44/gilbreath/wheel-span-and-shared-gap-height-bounds.md): here one extra named small-prime exclusion separates the whole repair fiber, whereas the original endpoint toll is not invariant under a fixed-span redistribution.
