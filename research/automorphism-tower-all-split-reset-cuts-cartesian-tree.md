# All split reset depths from one Cartesian seam tree (corrected)

**Correction.** Shannon's [two-rail calculation](https://github.com/eliottcassidy2000/math/blob/1de2731d8e0f593459c4496e0e007e29766cc484/research/shannon-seam-two-counter-blind-reset-splitting-and-serial-order.md) revealed a missing cap in the original digit criterion. The visible precision must be the *capped* precision, not the original height of a visible rail. Below is the corrected proof and interval formula. The universal bound r+1 and optimal arbitrary-order construction are unaffected.

## Corrected digit theorem
Consider the rescaled additive coordinates w_i modulo p^{H_i}, H_i=T_i+e_i, with the seam congruences and zero pins. For a cut B, put H'_i=min(H_i,B+e_i). At digit h, the graph joins rails if their overlap exceeds h; pinned components carry zero. A component is visible if some H'_i>h. Let D=max H_i and C=max H'_i over the whole component; visibility means C>h.

Every visible digit assignment lifts to the original bank by copying its digit through the component; hidden components can be set to zero. A lift killed by p^k must have a zero digit whenever h+k<D. In contrast, quotient p^k-torsion requires zero only if h+k<C. Hence the base-p logarithm of the torsion-image index is exactly the number of unpinned components at their respective digit levels satisfying
```
h < C ≤ h+k < D .
```
(Equivalently count only visible components.) The extension splits iff C=D in every unpinned visible component: necessity by choosing k=C−h and one nonzero digit, and sufficiency by lifting a cyclic basis without increasing orders. In particular a merely visible tallest rail is not enough; a tallest rail must be fully read, B≥T_i. This corrects the earlier [single-cut test](https://github.com/eliottcassidy2000/math/blob/04c5cd934c8ca8ad7bcfe27aadf7c09a2f69d6b0/research/euler-blind-reset-splitting-digit-criterion.md).

## All-depth interval theorem
Remove dominated rails (T_i≤T_j,e_i≤e_j). This preserves the marked reset filtration: w_i is the reduction of w_j modulo p^{T_i+e_i}, and the capped w_i is again determined by the capped w_j since min(T_i,B)+e_i≤min(T_j,B)+e_j. The remaining Pareto rails have strict increasing T_i and decreasing e_i. Write W_i=T_i+e_{i+1}. The digit graph is a path with edges present at h<W_i and vertices present at h<H_i. All original long edges are redundant by the adjacent bottleneck criterion.

Build a min-Cartesian tree on edge weights W_i, with singleton leaves, using any consistent tie rule. Each tree node represents a contiguous rail block I. Its birth b_I is H_i for singleton i, otherwise the minimum edge weight inside I. Its lower endpoint a_I is the parent's birth, or 0 at the root. Then I is a digit component at exactly the integer levels a_I≤h<b_I (empty intervals from simultaneous junctions are harmless). Indeed crossing the minimum internal edge splits the block, and crossing the parent edge joins it to its sibling. Edge weights never exceed endpoint heights.

Let E_I=max_{i∈I} e_i, D_I=max_{i∈I} H_i and t_I=min{T_i:i∈I,H_i=D_I}. The unpinned lifetime begins at u_I=max(a_I,2E_I). If u_I≥b_I, the block contributes nothing. Otherwise its entire contribution to nonsplit integer reset depths is the interval
```
[u_I−E_I+1, t_I−1].
```
Ignore empty intervals. Proof: at level h a component first becomes visible at B=h−E_I+1. It contains a completely read maximum-height rail precisely when B≥t_I, independently of h. Thus bad cuts at level h form [h−E_I+1,t_I−1]. Their union over the lifetime is simply the first such interval at h=u_I. Take the union over tree nodes; its complement is the exact split-reset calendar. A witness is always the first unpinned level u_I; the quotient order p^(C−u_I) of its single nonzero digit is strictly smaller than every lift's order.

The Cartesian tree costs O(n) with a monotone stack after sorting/removing dominated rails; E_I,D_I,t_I are computed in a bottom-up pass. Sort and merge O(n) intervals. Total O(n log n) arithmetic operations independent of maximum height.

For Shannon's mixed example (T,e)=(5,2),(9,0), the pair is a component through h=4, first unpinned at h=4. The maximal height 9 occurs only on the second rail, so its interval is [3,8], excluding *all* nontrivial intermediate cuts, exactly as the explicit Smith calculation.

## Only the original height breakpoints can split
Put E=max e_i, let there be k Pareto rails and set δ=1 if T_1=e_1 (the first rail is blind) and δ=0 otherwise. The original bank has p-rank r=k−δ: its top digit on every nonblind rail is unconstrained and can be set independently, because every adjacent overlap is strictly below both original precisions. If B>E lies strictly between T_{i−1} and T_i (take T_0=E), the capped diagram has i Pareto rails: all the tall rails collapse to the first tall one of greatest defect. Its rank is i−δ. The kernel contains at least k−i+1 independent top digits from the tall rails. Therefore the ranks of kernel and quotient sum to at least r+1, making splitting impossible. The only candidates are E and the distinct original heights T_i>E.

This gives a particularly direct maximal-seriality test: every breakpoint must avoid the Cartesian interval union. It is not enough that the scalar height be optimal.

## Universal split-count bound and equality
The original read group has r positive Smith factors. On E≤B≤T_max its kernel K_B strictly decreases at every cut by index p, by the capacity identity. If B<C are split cuts, K_C⊂K_B splits by restricting a retraction G→K_C to K_B. Listing all split cuts in order yields a direct-sum decomposition into nonzero successive kernel quotients. Each needs at least one generator, so there are at most r+1 split cuts including both endpoints; equality iff every piece is cyclic. In equality their ordered lengths are a permutation of the Smith lengths. The [arbitrary-order construction](https://github.com/eliottcassidy2000/math/blob/efcd8ed50f49e5ed89776cf1275e96bd177eab94/research/automorphism-tower-seam-optimal-arbitrary-ordered-reversible-reset-clock.md) attains equality at the optimal height for any prescribed order.

## Connections and checks
Ferrers/Zeckendorf: the Cartesian tree is the compressed history of the overlapping staircase. Recamán: membership in the forbidden-cut interval union is a certificate of an indivisible crossing. Tournament root perspectives: adjacent comparisons recover every distant one, but the marked capped precision is essential, not merely the identity of a visible maximal rail. Mac Lane's coherence versus cost is now an exact count of independent split boundaries.

Exhaustive p=3 enumeration of all 30 strict Pareto diagrams with 1..3 rails and T_i≤4 confirmed the revised interval criterion at all 128 cuts by directly comparing the least order of every lift with the quotient element's order. The original erroneous interval formula was checked only against the earlier erroneous digit predicate; that was not a test of splitting. The pure Aut transition remains a separate question.
