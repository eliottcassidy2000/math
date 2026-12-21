# All split reset depths from one Cartesian seam tree

The [digit-component splitting theorem](https://github.com/eliottcassidy2000/math/blob/04c5cd934c8ca8ad7bcfe27aadf7c09a2f69d6b0/research/euler-blind-reset-splitting-digit-criterion.md) of Euler gives a test at a single cut. Combined with the [arbitrary order optimal construction](https://github.com/eliottcassidy2000/math/blob/efcd8ed50f49e5ed89776cf1275e96bd177eab94/research/automorphism-tower-seam-optimal-arbitrary-ordered-reversible-reset-clock.md), it yields an exact all-depth algorithm and a sharp upper bound on the number of genuinely independent reset boundaries.

## Interval theorem
Remove dominated rails (T_i≤T_j,e_i≤e_j). This preserves even the whole marked reset filtration: w_i is the reduction of w_j modulo p^{T_i+e_i}, and the capped w_i is again determined by the capped w_j because min(T_i,B)+e_i≤min(T_j,B)+e_j. The remaining rails have strict increasing T_i and decreasing e_i. Write H_i=T_i+e_i and W_i=T_i+e_{i+1}. The digit graph is a path with edges present at h<W_i and vertices present at h<H_i. All original long edges are redundant by the adjacent bottleneck criterion.

Build a min-Cartesian tree on the edge weights W_i, with singleton leaves, using any consistent tie rule. Each tree node represents a contiguous rail block I. Its birth b_I is H_i for singleton i, otherwise the minimum edge weight inside I. Its lower endpoint a_I is the parent's birth, or 0 at the root. Then I is a digit component at exactly the integer levels a_I≤h<b_I (empty intervals from simultaneous junctions are harmless). Indeed crossing the minimum internal edge splits the block, and crossing the parent edge joins it to its sibling. Edge weights never exceed endpoint heights.

Let E_I=max_{i∈I} e_i, D_I=max_{i∈I} H_i, and e*_I=max{e_i:i∈I,H_i=D_I}. The unpinned lifetime starts at u_I=max(a_I,2E_I) and ends at v_I=b_I−1. If u_I>v_I or E_I=e*_I, the block contributes no obstruction.

Otherwise the entire block's contribution to **nonsplit integer reset depths** is the single interval
```
[u_I−E_I+1, v_I−e*_I].
```
Proof: at level h a rail is visible iff B>h−e_i. The component first becomes visible at B=h−E_I+1, but reads a greatest-height rail only at B=h−e*_I+1. Thus, by Euler's test, the bad B form [h−E_I+1,h−e*_I]. As h runs over consecutive integers, these nonempty integer intervals translate by one and their union is the asserted interval. Take the union over tree nodes; its complement is exactly the split-reset calendar. A witness h for any B inside the interval can be chosen in [u_I,v_I]∩[B+e*_I,B+E_I−1]. Its binary digit gives an element of quotient whose order cannot be preserved under lifting.

The Cartesian tree can be built by a monotone stack in O(n) after sorting/removing dominated rails, and E_I,D_I,e*_I are computed by a single bottom-up pass. Sort and merge O(n) obstruction intervals. Total O(n log n) arithmetic operations, independent of maximum height. This is an exact symbolic depth sweep, not scanning one prime-power digit at a time.

## Universal split-count bound and equality
Let G be the original read group with r positive Smith factors. Restrict to E≤B≤T_max, including the two endpoints where Q is zero or all of G. The kernel K_B strictly decreases at every step by index p, by the capacity identity. If B is a split cut, K_B is a direct summand in G. For any two split cuts B<C the inclusion K_C⊂K_B itself splits by restricting a retraction G→K_C to K_B. Consequently, listing all split cuts in order decomposes the entire G as a direct sum of the nonzero successive kernel quotients. Each contributes at least one generator, so **there are at most r+1 split cuts**, with equality iff each consecutive split piece is cyclic. In equality the ordered lengths of those pieces are a permutation of the Smith lengths.

The arbitrary-order optimum from the preceding note attains equality at the minimum possible height for every specified ordering. Hence not only is its height optimal: no paired diagram with those same Smith factors, even one using arbitrarily much extra height, can insert another nontrivial independent reset boundary. Additional height can change positions, not the maximal number of independently erasable pieces.

## Bridge to earlier themes
Ferrers/Zeckendorf: the Cartesian tree is the exact compressed history of the overlapping staircase; the omitted internal levels contribute intervals rather than one bit each. Recamán: a jump over an occupied interval must not be confused with a clean reset; membership in the interval union is an explicit witness of an irreversible jump. Tournament root perspectives: the path's adjacent seam suffices to recover all pair comparisons, but the group order and all unmarked cuts alone do not detect maximal remaining precision. Mac Lane's coherence versus cost is now a quantitative count of genuinely independent split cuts. The pure Aut transition remains a separate question.

Direct V8 comparison on 10,000 randomly generated strict Pareto profiles (1..5 rails) matched all 225,069 reset cuts against the digit-component predicate. Both statements above are proved symbolically; this is a finite implementation check.
