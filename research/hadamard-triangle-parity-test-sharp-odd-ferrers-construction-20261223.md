# Sharp triangle-test ratio by a cyclic Ferrers half graph

Circular pass 42, directory 000204. Source abstract only; independent graph parity geometry, no code implementation.

On K_n give each edge a bit. Let d be Hamming distance from its cut space (vertex-switching words), and t the number of triangles with odd edge sum. For d>0,
```
t >= n d/3.
```
Indeed every root v allows a unique gauge making its incident bits zero; in that gauge the remaining 1-edges are precisely odd triangles through v. Their count t_v>=d, and sum_v t_v=3t. Equality is exactly the condition that EVERY rooted gauge is minimum-weight, not just one.

**Sharp for every odd n=2m+1>=3.** On a circle label vertices 0,...,2m, give an edge the parity of its shorter circular distance. This assignment is cyclically invariant. Switch by the parity of the integer vertex label: for i<j the new negative edges are j-i>m. Now normalize root 0 by switching the last m sites. The only negative edges are between left sites L_i=i and right sites R_j=m+j (1<=i,j<=m), precisely when j<=i; root 0 is isolated. This is a literal staircase Ferrers diagram of m(m+1)/2 edges.

To prove this gauge is minimum, for any cut count positive crossing edges minus negative crossing edges. Pair the sites (L_i,R_i). Between any two distinct pairs exactly one of the four edges is negative. If both pairs are unsplit by the cut they contribute either 0 or 2 to the signed crossing count; if one or both are split they contribute 0 or 2 (two crossings, at most one negative). The internal edge of a split pair contributes -1, cancelled exactly by the +1 contributed by the edges from this pair to the root (one crossing). Unsplit pairs contribute 0 or 2 to the root. Thus every cut has nonnegative crossing sign, and switching cannot decrease the total number of negative edges.

Since the original bits are cyclically invariant every root has the same minimum. Consequently
```
d=m(m+1)/2,    t=n*m(m+1)/6,
t/d=n/3 exactly.
```
At n=5 it is the five-cycle switching class with d=3,t=5; n=7 gives d=6,t=14. The staircase pairing plus one root behaves differently from paired blocks without that single anchor.

**All n with an odd divisor >=3.** Blow up each vertex of an odd equality example into b clones, setting edges within a clone block to zero and using the original bits across blocks. Odd triangles occur only on three distinct blocks, so t scales by b³. A minimum switch can be chosen block-constant: fixing other blocks, the switched 1-edge count is a concave function of the number of switched vertices in this block (within-block contribution u(b-u); remaining contributions affine); one endpoint does no worse. Round each block in turn. Thus d scales by b² and equality remains exact. This covers all n>=3 except powers of two.

**Even obstruction at n=4,8.** If n is even and equality holds, take a root-normal minimum graph of 1-edges. Changing to the gauge at vertex v switches the cut of its negative neighbors, of size a=deg(v); equality of weights forces a(n-a) even, so a must be even. Minimality also forces a<=floor((n-1)/2) by singleton switching. At n4 these force every degree zero. At n8 they force degrees 0 or 2, so the negative graph is a disjoint union of cycles, with the isolated root. For nonempty such graph with d edges and Z negative triangles the odd triangle count is d(n-2)-2 Σ binom(deg(v),2)+4Z=d(n-4)+4Z>=4d, inconsistent with t/d=8/3. Thus the bound is strict there. Larger powers of two remain unclassified in this note.

Archive: Catalan cactus cycle closure (odd cycle pins root phase), balanced shore cyclic decoder (root freedom versus marked edge), odd/even cycle port kernels (duplicated shore vs distinct ports). Gauss's odd-cactus missing-edge theorem and mechanical circular coverage give complementary named-cut structures. This is a finite parity-test extremizer, not a new general local-testability/coding claim.
