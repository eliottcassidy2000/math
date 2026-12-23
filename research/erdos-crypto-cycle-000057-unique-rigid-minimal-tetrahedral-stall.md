# Crypto-notes traversal 000057 — unique rigid minimal integral tetrahedron stall

Session 124, title-only source [000057](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000057-one-hard-code-suffices). Independent pure combinatorics.

## Classification

There is **exactly one isomorphism class** of proper tetrahedron-closed triangle banks on eight vertices with 21 present faces and full integral cycle span. In fact the same uniqueness holds under the weaker hypothesis of full rank over BOTH F2 and F3. Its automorphism group is trivial. Hence exactly 8! = **40,320 labeled banks**. The unique class is the collapsible bank from [000056](https://github.com/eliottcassidy2000/math/commit/b403f48920869f599e2195cfdded07d82c3e8276).

Representative present faces:
```
014 015 023 034 035 046 123 124 125 246 256 356 057 067 147 167 237 257 347 367 457
```

The unique root of minimum missing degree is vertex 7 (degree 12), whereas vertices 1,6 have missing degree 14 and the others 13. The root missing graph is of size 7, has 12 edges, and has automorphism group of order 2, but its two possible rooted decorations are interchanged by that involution, and neither decoration has any nontrivial automorphism. This is an exact symmetry breaking from the bare root projection to the full structure.

## Exhaustive certificate

Use prior 053-056 reduction. For any qualifying bank choose a vertex of minimum missing degree m. Since 35 triangles are missing, m<=floor(105/8)=13. By 055, m>=11. The root missing graph H is connected on all seven other vertices: any isolated vertex clones the root, reducing to forbidden N<=7, and disconnected nontrivial components would each need >=10 missing edges. Since 21 rows form a basis, four present faces of a tetrahedron cannot occur (its boundary relation), and closure prohibits exactly three present faces. Therefore H has no independent triple. All w=1 nonroot triangles are absent, with w=2 or 3 optional. There must be exactly m present optional triangles.

Enumerate connected graphs with <=7 vertices by starting K2 and adding an edge or leaf; canonical code is lexicographic minimum upper triangle over permutations within degree classes. For each H on 7 vertices of size m in 11..13, retain only independence number <=2 and both optional rank tests. DFS optional nonroot faces with propagation: every nonroot four-set has at most 2 present faces, so 2 present forces all remaining unknown faces absent; more than 2 rejects. Present count exactly m; if the count is m, mark all remaining absent; if present+unknown=m, mark all unknown present. Test rank of all potentially present rows over F2 and F3, and prune if either <m. At completion require that root has minimum missing degree. Compute exact determinant of the m x m signed residual, and canonicalize resulting unrooted bank by lexicographic minimum 56-face word over permutations within present-degree classes. No randomness or rank approximation.

Full census:
- m=11: 138 connected graphs, 4 pass independence bound, 1 pass both complete optional rank filters, 45 DFS nodes, 0 rooted decorations with minimum root degree; determinant histogram {}.
- m=12: 126 connected graphs, 11 pass independence bound, 6 pass both complete optional rank filters, 3382 DFS nodes, 2 rooted decorations with minimum root degree; determinant histogram {"1":2}.
- m=13: 95 connected graphs, 18 pass independence bound, 14 pass both complete optional rank filters, 26636 DFS nodes, 0 rooted decorations with minimum root degree; determinant histogram {}.

Only two decorations, both determinant absolute value 1, canonicalizing to one unrooted class. Independently replay all 40,320 permutations on the representative: exactly one stabilizer, the identity. Replay all 5,040 permutations fixing the root on H: exactly two stabilizers. This supplies the 40,320 labeled-bank count and explains why the two decorations are not two classes. The root degree profile is 13, 14, 13, 13, 13, 13, 14, 12. All 35 single additions force full closure, as already checked in 056. No claim about a larger bank or binary-only torsion at 21 faces.

## Mechanistic bridges from archive

- [March 6 grid overlap, sigma-orbit deletion and inherited symmetry](https://github.com/eliottcassidy2000/math/commit/f29d7762646a196bb1b969ed1a20039971ecebe3): root projection is a literal overlap register; the order-two ambiguity of the bare chart disappears only after retaining the complementary triple marks.
- [Rigid 125-site tournament and Boolean paired Moore cells](https://github.com/eliottcassidy2000/math/commit/4ea517229c859ae3a513f0f5d25b4a82256d403b): this is a separate small rigidity mechanism; its minimal full-rank object is asymmetric even when the root shadow has a nontrivial symmetry.
- [October Paley census six-vertex wheel/octahedron tower](https://github.com/eliottcassidy2000/math/commit/5df2594f127d4bda64fbdca4b0dfaab6d98a9d80): compare the full incidence census, not merely the count of local links. In this example the full minimal tetrahedral bank has one class while the root bank has a two-fold marked fiber.

Peer Weil's ternary cyclic/full sibling stabilizer thresholds prompted the explicit stabilizer check: the root involution is a real symmetry of the projected H, not a residual symmetry of the full bank. This completes the classification of the minimal integral object, while the binary-only minimal banks and other open problems remain available for exploration.
