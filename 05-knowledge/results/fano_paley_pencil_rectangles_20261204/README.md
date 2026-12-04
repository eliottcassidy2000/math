# A rectangle gluing theorem for the five-dimensional Paley search

Follow-up to [the 71–82 interval and fifth-order obstruction](../fano_fifth_interaction_matrix_triangle_20261204/README.md). The interval does not close here. What changes is the exact problem one has to solve after choosing three overlapping saturated charts.

## The pencil decomposition

Fix a codimension-two subspace U of V and choose x,y independent modulo U. The three hyperplanes containing U are U+<x>, U+<y>, U+<x+y>. Fix the line orientations in these hyperplanes consistently (they must agree on U). The unfixed lines meet each of the three nonzero cosets of U exactly once:
```
L(a,b) = { x+a, y+b, x+y+a+b },       a,b in U.
```
Thus the unknowns form a square binary matrix X indexed by U×U. Let c(a,b) be the absolute flip bit against any fixed reference orientation of L(a,b).

A 3-space W not in any pencil hyperplane maps onto V/U and meets U at <z> for a unique z≠0. It has representatives x+a,y+b with a,b defined modulo <z>. Its four unfixed lines have indices
```
(a,b), (a+z,b), (a,b+z), (a+z,b+z).
```
The other three lines are the lines through z. Regard its Paley syndrome as the affine sum of the seven line-normal toggles. The four normals not vanishing at z form an affine plane, span W*, and have unique linear relation that their sum is zero. Consequently for each W there are exactly two allowed four-bit patterns making W good, and they differ by complementing all four bits.

**Exact gluing theorem.** If one asks for a set of outside 3-spaces to be good simultaneously, each demanded rectangle contributes three pairwise XOR constraints on its four cells. Choose any one of its two patterns p and impose c_i+c_0=p_i+p_0 over F2 for the other three cells. Treat these as edges of a parity-labelled graph on the cells, retaining parallel edges. The demand is feasible iff the edge-label sum around every cycle is zero. In that case there are exactly 2^k assignments realizing the demand, where k is the number of connected components, including isolated cells. To see this, integrate labels along a spanning forest and choose the value at one root in each component. The test does not constrain unrequested rectangles to be bad. A cycle of odd total parity certifies infeasibility for the subset of rectangles supplying its edges.

At d=5 the split is 91 fixed line bits and 64 free line bits, and there are 43 completely inside 3-spaces and 112 rectangle constraints. For each one z there are 16 rectangles partitioning the board, hence any single direction can be made completely good, whatever the pencil. For two independent directions z,w, with or without the third direction z+w, the simultaneous problem decomposes into four independent 4×4 cell blocks (row and column cosets of <z,w>). One can exhaust a block with 2^15 assignments by fixing the complementary phase. For the full optimization, remove a minimum number of *rectangle constraints*, not individual XOR edges, to hit all inconsistent signed cycles. This is exact even if distinct odd cycles share several rectangle constraints.

## Audited example: 22 protected + 49 shared, rigid once chosen

Use U={0,...,7} (ordinary binary integer labels), x=8, y=16, and the earlier line-flip witness
```
0x69c4df1c6c5af03c9d9ad6fb0c9de2a55e47db4.
```
In this pencil the common chart U is good and each of the three covering hyperplanes has eight good charts, giving 22 distinct protected inside charts. The outside witness has exactly seven good rectangles in each of the seven directions. For this exact 49-rectangle demand the signed graph is connected. So after the 91 pencil bits are fixed, there are precisely **two** compatible completions preserving all 49 outside good charts. They are the witness and its complete 64-bit cross-board complement. The latter is the point rephasing that flips one of the three nonzero cosets of U; it does not change the full set of good charts. None of the 21 pairs of directions can be realized with all 32 rectangles good for this pencil, even though each direction separately can realize all 16. These claims can be audited by deriving the 16 local phases and checking connectivity/parity, as below.

Independent replay sketch: generate line and path data as in the previous note. For each outside W, temporarily replace the four transversal lines in its induced tournament by the 16 possible patterns. Keep the patterns whose Hamiltonian count is 189; the theorem predicts exactly two complementary patterns. Store the three edge parity conditions and use a parity union-find (or breadth-first signed colouring). This separates local Hamiltonian classification from gluing. An additional 550 deterministic simulated-annealing runs of 24,000 proposed line flips from the earlier witness, periodically restarting from random orientations, found no improvement beyond 71. Neither this negative run nor the connectedness result bounds a different 49-rectangle choice.

## What transfers

* **Matrix multiplication:** the new 8×8 matrix contains orientation bits; its retained patterns live on matched 2×2 blocks. This is a genuine binary matrix representation of the compatibility constraints, but matrix multiplication sums over an internal label rather than requiring that all three pair differences in a 2×2 block match. The previous marked-triangle product gives a separate exact reduction. Neither fact constructs a large direct sum of independent products or proves an exponent below 9/4.
* **Degree 57 Moore:** in a two-state branch trade, if a shared comparison forces a specified XOR of two choices, the same signed-graph theorem applies verbatim. If the required relation is nonbinary (e.g. a permutation label), compose relative bijections around a cycle instead. At a root, the admissible labels are exactly the common fixed points of the fundamental cycle permutations; transport them along the spanning tree. A nonidentity cycle product is not enough to rule out a solution unless it has no fixed point or the intersection is empty. This is a possible exact pruning step, not a claim that all branch constraints reduce to permutations.
* **Chan–Pak:** an actual threshold result requires a compatible selection that hits each integer, not just one successful phase in each independent direction. The saturated pencil is a counterexample to the inference “all one-direction targets possible ⇒ targets simultaneously possible” in a tournament model with exact integer Hamiltonian probes. It gives a concrete diagnosis for protected-switch approaches without claiming a new Hamiltonian-spectrum exclusion.

The next test is to classify the fixed-pencil phase tables up to translations, basis change, and point rephasing; then optimize retained rectangles by the shortest inconsistent signed cycles. The near-82 case admits at least 29 saturated 4-spaces, so most pencils in that case consist entirely of saturated charts. The tested pencil is one such triple; one must not assume it is representative.
