# Three precise transition laws at 63, 64, 65

Continues [the sparse signed-carrier determinant](SPARSE-CARRIERS-SIX-AND-THIRTY-SIX.md), [the rank-36 tied-index calculation](VITALI-OBSERVERS-AND-RANK36.md), [the square-sum dyadic detours](../square_sum_moore_chanpak_dyadic_detours_20261205/README.md), [the 7–21–63 Chan–Pak crossing](../chanpak_63_octonion_and_transitive_port_barrier_20261202/README.md), [the F64 8×8 Paley board](../f64_56_63_64_paley_and_fibonacci_fano_20261204/README.md), and [the split/nonsplit tori](../canonical_tournament_grammar_and_fermat_norm_levels_20261205/README.md).

## 1. Compare the lists first, before transporting anything

Successive differences of (2,3,6,18,36) are (1,3,12,18). All positive pairwise differences are 1,3,4,12,15,16,18,30,33,34. Of the order-six determinant values (4,6,8,12), exactly 4 and 12 appear among those differences: 6−2 and 18−6. The difference pattern inside the determinant list itself is (2,2,4). The lists have different construction laws.

There is useful exact arithmetic on both sides. Every displayed dimension divides 36. Measuring reciprocal tuple budgets in units of 1/36 gives (18,12,6,2,1), and the first three contributions add to 36. That is the exact critical exponent 1 for the base ranks 2,3,6. In the determinant list 6 is the connected-tree value while 4,8,12 are the negative-cycle channel 4 times a tree of size 1,2,3. Adding a vertex to that tree adds 4, not a new fourth power. The determinant is a product of independent component contributions; the representation exponent is a sum of independent index contributions. On either side identifying choices changes the budget: joining components loses independent determinant factors, tying indices replaces a sum of exponents by their minimum. Neither budget alone gives all the underlying arrangements.

## 2. The determinant clock is an exact base-four clock

The complete positive spectrum at n vertices is n together with
```
4^k {1,2,...,n−3k},  1 <= k <= floor((n−1)/3).
```
This follows from the signed-carrier theorem: one tree of size t and k unbalanced unicycles need at least t+3k vertices, and any extra vertices can hang as leaves off an unicycle without changing the determinant. The maximal determinant for n=3m+s, s in {1,2,3}, is s·4^m. Indeed increasing k replaces 4^k(n−3k) by 4^(k+1)(n−3k−3), a nondecreasing move whenever legal; there is a tie in the last move for s=1.

For D>0, write D=4^k t with 4 not dividing t. Its least legal size is exactly t+3k. In the earlier minimum formula, adding a factor 4 costs three vertices but lowers a tree of size 4t' to size t'; the net cost is 3−3t'≤0. This proves the exact recurrence
```
least_size(4D) = least_size(D)+3.
```
So at (63,64,65) the least sizes are **(63,10,65)**. At 64 there are two minimum component profiles: a singleton with three negative triangles, or a four-vertex tree with two negative triangles. At 63 and 65 the graph must be a tree at its least size, since they are odd. This sharp drop is a rigorous macro/micro distinction due to divisibility by four, not an implication about Moore graphs or tournament path totals.

## 3. A least legal handoff in the mixed simplex basis

Use the three base axes 2,3,6, and couple 18 and 36 at a common index j. Denote their joint offset by H_j=S18(j)+S36(j). With 0 allowed, the first values are H_0=0,H_1=2,H_2=56,H_3=893. Consider a +1 move changing just one index, with the others fixed.

**Unit-run rule.** For any set of independent simplex axes of degrees at least 2, the only +1 one-index edit is changing a zero index to a one. This is because S_d(1)−S_d(0)=1, while each subsequent increment is at least d. A run of length b therefore exists at a target precisely when that target has a representation with at least b zero axes. In the three-axis base a run of two successive +1 single-index moves exists from M exactly when M is zero or itself one simplex value on some base axis. In a block of tied axes with common index, a +1 block edit is impossible if it involves at least two axes; the first jump is already at least two.

Consequently **the least common high index supporting a base-edit run 63→64→65 is j=2**:
- j=0 leaves 63, not a single base value. There are actual one-step lifts for each of the two moves, but they cannot meet on the same 64 board. At 64 the incoming ports produce (1,5,3),(1,6,2),(7,5,1) and the only outgoing port is (8,0,3), with index order (2,3,6). These lists follow by comparing the three finite simplex shelves through 65, or by enumerating the zero coordinates.
- j=1 leaves 61, a base hole.
- j=2 supplies the **56** offset. The remaining target is 7, the first nontrivial rank-six value. Keep it fixed and fill the two empty axes: (0,0,2)→(1,0,2)→(1,1,2). This gives (56+7,56+8,56+9) on one board with no change in the tied index.

Thus the old 8×8 split into 56 nonloops and 8 diagonal cells has a literal arithmetic counterpart at these heights: 56 is the common-index shelf offset, while 7,8,9 form the residual route. This makes no identification of individual array cells with simplex summands, and does not assert an equivalent Chan–Pak switch.

## 4. The square-sum route distinguishes the three labels again

In Q65 the neighbor sets of 63, 64 and 65 are, respectively,
```
{1,18,37,58}, {17,36,57}, {16,35,56}.
```
None of the labels is adjacent to either other, and the sets are pairwise disjoint. The older 63→1→35→65 is the unique three-edge route between the flank labels at this size (check the cross pairs). Neither neighbor set of 63 or 65 has a square-sum edge to the middle label's neighbor set. The central label is therefore distance 4 from each flank, witnessed by 63→1→8→17→64 and 64→17→8→56→65. Thus a consecutive numerical triple need not be a path or even have its central label geometrically midway. The shell 64 remains physically important at order 36: it supplies 28–36, the old unblock for the marked 15→1→8→17 Hamilton cycle.

In the independent Chan–Pak clock, 63 is the first realized height in the ternary chain 7→21→63, and also the binary (2x+1) height 2^6−1. The controlled crossing already has its own [proof and limitations](../chanpak_63_octonion_and_transitive_port_barrier_20261202/README.md). Our successive unit edits concern simplex representations, not literal arc flips at those path heights.

## 5. One finite field that really contains the three clocks

For q=4^r put d=2^r. The primitive triangle (q−1,2d,q+1) follows from (q+1)^2−(q−1)^2=4q. In the field projective model the same three numbers are the split scaling group size q−1, the affine translation group size q, and a regular nonsplit group on P^1(F_q) of size q+1. For the last group multiply the two-dimensional F_q-vector space F_(q²) by field units and quotient by scalar units: the resulting cyclic group acts freely and transitively on one-dimensional subspaces. For q=64 these are 63 (the old 7×9 split, also 3×21), 64 (all six-bit slots, 56 plus the diagonal), 65 (5×13, the projective line).

A precise split/nonsplit selector: for nonzero trace t in F_q, the inverse-pair equation X²+tX+1=0 becomes y²+y=1/t². The map y↦y²+y has kernel of size two and image the absolute trace-zero hyperplane, so this is split iff Tr_(F_q/F_2)(1/t)=0. Otherwise the roots are conjugate in F_(q²) and their product one puts them in the norm-one torus. Of the q−1 nonzero traces, q/2−1 are split and q/2 nonsplit; at 64 these are 31 and 32. The omitted t=0 is the repeated-root case. These are exact selector counts, not a map between the projective field geometry, graph determinants, and Hamilton totals. Their common grammar is a budget of independent pieces, a marked gate at which independence changes, and a distinct rule for what information survives that gate.
