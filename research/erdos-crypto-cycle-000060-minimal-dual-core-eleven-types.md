# Crypto-notes traversal 000060 — minimal dual core completely classified: eleven types at eight vertices/seventeen triangles

Session 127. [000060](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000060-quantum-decoding-search-to-decision) title only. Independent pure combinatorics.

## Sharp minimum by a counting proof

A nonempty 2-dimensional triangle core has no used edge of degree 1. Suppose its top boundary is injective over F2. Then any minimal such core has **at least 8 vertices and 17 faces**; the two bounds attained simultaneously by the example in [059](https://github.com/eliottcassidy2000/math/commit/7c9ac97bc7dc4a2d41961c1f1c39dd6c1df76e41). Consequently the codimension-three primal stall of 059 is sharp also in total vertex count and missing facet count.

Proof: take a connected component of the underlying used graph, with v vertices,e edges,f triangles. Top injectivity gives f<=e-v+1. Sum of all face boundaries is a nonzero cycle over F2, so at least three edges have odd degree. Every used edge has degree>=2, thus 3f>=2e+3>=2(f+v-1)+3, i.e. **f>=2v+1**. For v<=6 this contradicts e<=C(v,2). For v=7, equality forces e=21,f=15, just three edges of degree3, forming a triangle; all other edges degree2.

Label exceptional triangle 012. Face012 cannot be included (sum of all faces plus 012 would be a nonzero 2-cycle). On each exceptional edge choose exactly three of the four possible third vertices {3,4,5,6}; call the single omission x_ij. At each special vertex i the special-to-extra edges have total deficit two after the nine two-special faces are fixed. This forces exactly one one-special triangle at i, with other vertices x_ij,x_ik, distinct. Thus the three omitted extras are pairwise distinct; rename to x01=3,x02=4,x12=5. Three remaining all-extra triangles must be 346,356,456 (the three marked-pair edges already occur once; the other three edges need degree2). Now remove 016,026,126 from the fifteen-face collection. Every used edge of the remaining twelve-face collection has even degree: special edges lose one and become degree2, edges incident 6 and a special vertex lose two, all others unchanged. This is a nonzero binary top cycle, contradiction. So v>=8, f>=17. Disconnected collections cannot beat the bound, since each nonempty edge-connected component individually has injective top boundary.

## Complete equality classification

At v=8,f=17 the inequalities force e=24, just three degree-three edges forming exceptional triangle and all other used edges degree2. Fix triangle 012 by relabeling; face012 excluded as before. The used graph is K8 minus four of 25 remaining edges (12,650 candidates). Quotient by S3×S5 preserving the exceptional triple: **70** support graph orbits. For each, enumerate triangle subsets by exact edge-degree quota: target 3 on exceptional edges, 2 on every other used edge, zero on missing edges. A remaining quota zero forces all unknown incident faces absent; if remainder equals available unknowns, force them present; quota overshoot or insufficient capacity rejects. Branch on any undecided face after propagation. At terminal, compute signed 17x17 cycle-coordinate determinant by choosing a spanning tree and eliminating tree coordinate rows. Canonicalize triangle bank by lex-min face word over S3×S5; every isomorphism must preserve exceptional triangle.

Exact counts: 70 support orbits, 12650 labeled with marked triangle, 2138 propagation nodes; 272 degree completions. Determinants absolute value: {"0":206,"1":36,"3":30}. The 66 binary-full completions give exactly **11** unrooted classes: seven unimodular, four C3 torsion. All seven integral types rigid, two ternary types rigid and two with order-two stabilizer. Labeled count = 7*8! + 2*8! + 2*8!/2 = **403,200**, of which 282,240 integral and 120,960 ternary.

Below are all representatives (triangles listed); d is determinant absolute value, a is automorphism order.

- 1. d=1, a=1, 014 015 016 025 026 027 047 123 124 127 137 156 236 245 367 457 567
- 2. d=1, a=1, 014 015 017 024 026 027 056 123 125 126 136 147 237 245 367 457 567
- 3. d=3, a=1, 014 016 017 025 026 027 045 123 124 125 137 156 236 247 367 457 567
- 4. d=1, a=1, 014 015 016 024 026 027 057 123 125 127 136 147 235 246 357 367 467
- 5. d=3, a=1, 014 015 016 025 026 027 047 123 124 127 136 157 235 246 357 367 467
- 6. d=1, a=1, 014 015 017 025 026 027 046 123 124 126 136 157 235 247 357 367 467
- 7. d=3, a=2, 014 015 016 024 025 027 067 123 126 127 135 147 234 256 347 356 367
- 8. d=1, a=1, 014 015 016 025 026 027 047 123 124 127 135 167 234 256 347 356 367
- 9. d=1, a=1, 013 014 016 023 025 027 047 056 124 125 126 137 157 237 246 467 567
- 10. d=1, a=1, 013 014 015 023 026 027 046 057 124 125 126 137 167 237 245 456 567
- 11. d=3, a=2, 013 014 015 023 024 026 057 067 125 126 127 136 147 237 245 367 457

For every class, all 17 single triangle deletions cause the remaining 16 facets to free-edge peel entirely. Thus every corresponding codimension-three primal stall is maximal proper, with repair count one.

Noncommutative group replay: choose spanning tree lex-first among used edges; remaining 17 edges generators. Each triangle abc imposes g_ab g_bc g_ac^-1, tree edges identity. Apply shortest-relator/least-index single-occurrence Tietze elimination with free and cyclic reduction as in 058. All seven unimodular presentations empty; four ternary presentations end with a sole generator and cube or inverse-cube relator. Hence the 7 integral types have pi1=0 and zero reduced integral homology (therefore contractible by Hurewicz/Whitehead); the 4 ternary types have pi1=C3 and H1=C3. No free edge exists in any of the eleven.

## Reproduction outline

Enumerate four-subsets of nonexceptional edge list; skip support mask already in marked-orbit set; add all 720 permutations of mask to that set. Generate all triangles within support except 012. For each edge list incident candidate indices and required degree. DFS array entries -1 unknown,0 absent,1 present, propagate degree bounds above. Every terminal has exactly17 faces. For determinant, greedily choose spanning tree in sorted edge order; use the 17 non-tree edge coordinates, row coefficients +1 on ab and bc and -1 on ac. Bareiss exact elimination. Ignore even determinants for binary classification; lexicographic canonicalization and stabilizer count over S3×S5. Every actual automorphism preserves the odd-degree triangle, so this restricted group gives the full stabilizer.

## Archive bridges

- [Signed selection pseudoforest and Euler characteristic laws](https://github.com/eliottcassidy2000/math/commit/8df5577e82de2924c43e734308216679c05a111c): the equalities f=e-v+1 and 3f=2e+3 identify the actual first Euler threshold.
- [Odd-prime physical cuff triangle components](https://github.com/eliottcassidy2000/math/commit/319fd9c2d05300262d23306428240673ae8fcfe8): the three excess odd edge incidences must literally be one triangular cuff, not three unrelated exceptions.
- [Divisor cutoff / modular Euler characteristic / dyadic Moore obstruction](https://github.com/eliottcassidy2000/math/commit/cbf1cef1149a829b91697df412cb1fa3e5bfb440): our rank-one sharp Euler budget separates seven acyclic and four ternary structures, another concrete finite cutoff.

Extends peer tetrahedral rank-vs-closure work from the primal eight-vertex 1+5 atlas to a dual 7+4 atlas with completely elementary lower bound. The original Erdős conjectures remain unresolved.
