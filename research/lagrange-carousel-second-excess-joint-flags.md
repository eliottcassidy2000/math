# Second rooted carousel excess: a joint two-boundary count

Use the [first-excess formula](https://github.com/eliottcassidy2000/each-problem/commit/3ace8d0f2f05694ee147510c5a40959323a4dc2b) and strict uncrossing. Write J for the total between-window inversions in the two target shore orders. The additional cost relative to stable sorting is J+2Q with Q>=0. Therefore the exact second coefficient is obtained by the following disjoint construction:

* J=0: take the degree-two coefficient of the product of local excess polynomials.
* J=1: start from a clean first-excess target and perform one cheap adjacent boundary swap, reading first/last flags at this target (not at a minimum alone).
* J=2: start from any clean optimum and perform two successive inversion-increasing adjacent swaps, each costing one in its current state. Deduplicate the final order pairs, or require that the path reverses the canonical stable sort with a specified shore and first-inversion priority.

This is exhaustive since a more expensive swap costs three, and J cannot exceed the total excess. Ordinary unmarked counts merge the J=2 targets; for a named two-boundary read there is a sharper formula.

## Opposite edges of the same window

Pad a window of length b>=2 with one spectator pair at each end. In a clean optimum perform the O-shore swap just to its left and the I-shore swap just to its right. They change disjoint sets of arcs: left uses its first I site and first O site, right uses its last O and last I. Each swap costs one iff its corresponding inside-window diagonal mark was wrong. Stable sorting recovers the starting target uniquely. Hence the number of second-excess targets with exactly those two named inversions is the **joint** count of optima having both wrong diagonal contacts. It is not a product of the separate boundary counts.

For an actual example, use the following rooted nine-site adjacency matrix (O=1..4, I=5..8, root 0):
```
011110000
000100111
010100101
000011110
011001010
111000001
100011010
101001001
100110100
```
Each row has four ones, and both shores are strong. Enumerating the 4!^2 target order pairs with cost
`sum_(i<j) (2-A[O_i,O_j]-A[I_i,I_j]) + sum_(i,j) 1[A[O_i,I_j] != 1[i>=j]]`
gives minimum 7 and precisely
```
O       I       first wrong   last wrong
2134    6758         0             1
2341    6758         0             0
4213    7865         0             0
4213    8675         1             0
```
The individual counts are both one, yet the named two-boundary second-excess count after padding is zero. This exhibits actual anticorrelation, and the exact formula identifies the joint register needed for this marked contribution. It does not by itself exhibit two boards with the same entire first-excess ledger and different *unmarked* second coefficients.

## Two swaps at the same cut

Swapping both shores across a single boundary is never a second-excess contribution. On its four sites the chart cross matrix is [[1,0],[1,1]]; swapping both rows and columns changes just the two off-diagonal (between-window) arcs. Both of those were correct and become wrong, and the two internal shore inversions also become wrong. Thus this double swap always costs four, even if each swap individually was cheap because of the adjacent wrong diagonals. This is why the two-swap replay has to price the second move on the updated order.
