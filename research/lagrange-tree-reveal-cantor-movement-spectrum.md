# Full movement spectrum for minimum-total tree reveals

[Hardy's sharp two tradeoff points](https://github.com/eliottcassidy2000/math/blob/2c45c6cd1d6a5940a4074f5434b8c736a235c624/research/hardy-tree-balanced-reveal-phase-sharp-movement.md) leave a structured set between them. For a d-ary tree of depth n≥3, let N=d^n and E=(N−d)/(d−1). Restrict to all-window-optimal orders at the minimum total N+E coordinate changes, with a named start and fixed branch labels.

Choose any subset S of {2,…,n−1}. The entire set of attainable multi-move counts is
```
M = E − Σ_(j∈S) N/d^j .
```
Each M has a unique such binary mask S. For S empty, the only peak is 2. For S nonempty, the exact possible peaks are **3 through |S|+2**, inclusive. In particular allowing a peak of 4 or more never adds a new attainable multi-move count beyond peak ≤3.

## Proof by laminar change classes

Hardy's equality characterization says coordinate 1 changes every time and coordinate j+1 changes exactly on one residue class modulo d^j, for j=1,…,n−1. The phase at each depth is chosen independently, along with one permutation of branch labels per coordinate. Residue classes at these moduli are nested or disjoint. In increasing j, a new change class contributes either its full weight N/d^j to the union, or zero if it is already contained. Let S record the latter depths. This proves the necessary formula for M, with uniqueness because base d recognizes each 0/1 digit. Any chain of h extra classes uses at least h−1 of the contained depths. So peak is at most |S|+2 and only S empty permits peak 2.

For the converse, start with a named depth-one change class. Place all later classes j outside S in a separate depth-one sibling, mutually disjoint. In that sibling, putting one class at each selected deeper depth is feasible by the sum of their sizes (strictly less than capacity); choosing levels in order means previously used subtrees only eliminate whole cells. For desired peak K≥3, place the first K−2 classes of S as a nested chain inside the named first class. Let j₀ be the earliest class of this chain. Put the remaining classes of S disjointly in a sibling of the depth-j₀ class inside the same depth-one branch. Their depths exceed j₀ and again their total size is strictly less than capacity. Thus every requested overlap is realized while the deepest chain has exactly K−1 extra classes.

## Counts and the ternary example

An exact histogram needs no individual leaf orders. At depth j keep counts c_h of the depth-j cells already covered by h selected shallower classes. Begin at depth one with c₀=d. Choosing h is weighted by c_h, moves one cell from h to h+1, and multiplies the updated counts by d for the next level. Update the cumulative multi-move union by N/d^j only for h=0, and update the peak by h+2. Finally multiply every phase count by (d!)^n for the label permutations. This counts all named-start minimum-total orders.

For the 81-leaf ternary tree, the complete table before the common label factor 6^4 is:

| Multi-moves | Peak | Phase assignments |
|---:|---:|---:|
| 27 | 3 | 54 |
| 27 | 4 | 27 |
| 30 | 3 | 162 |
| 36 | 3 | 216 |
| 39 | 2 | 270 |

The recurrence independently matched exhaustive named phase choices in nine (d,n) cases (80,686 assignments in total, d=2 through 5, n=3 through 5).

## The limiting cost set

For fixed d the normalized saving (E−M)/N is exactly a finite base-d expansion with digits 0 or 1 beginning in position 2. As n increases these sets converge to an interval for d=2 and a two-branch Cantor set for d>2. The familiar ternary middle-third Cantor set appears up to scale in the 3-ary model. This is a deterministic movement tradeoff, distinct from the [three-choice Sierpiński sampling law](lagrange-gilbreath-triangular-ramp-sierpinski-split-law.md) for Lucas ramp splits, and not a reconstruction threshold for noisy channels.
