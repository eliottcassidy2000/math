# Two clocks on the square-sum reveal, and 10800 versus 30240

This continues the [Pythagorean cube clocks](../pythagorean_cube_clocks_20261204/README.md). The modular defect and the graph filtration are different objects. Their useful common invariant is a test for a joint correction.

## 1. The 3,4,5 handoff occurs in the leaf-only chart

Write Q(V) for the simple graph on V joining distinct labels with square sum, and Q_n for V=[1,n]. Q_12 has exactly three components, all paths:

| Old vertex count | Path | Old edges | Leaves from 16,17,18 | New edges |
|---|---|---:|---|---:|
| 3 | 2–7–9 | 2 | 18 at 7, 16 at 9 | 4 |
| 4 | 11–5–4–12 | 3 | none | 3 |
| 5 | 8–1–3–6–10 | 4 | 17 at 8 | 5 |

Thus Q([1,12] ∪ {16,17,18}) still has three components. Its vertex counts are 5,4,6 in old component order; its edge counts are 4,3,5. This is not a componentwise shift: the two shorter paths swap the 3 and 4 labels, while the long one retains 5. For a tree with v old vertices and l new leaves, the new edge count is v−1+l. A permutation pi of the old sizes can therefore be realized with leaves exactly when all l_i=v_pi(i)−v_i+1 are nonnegative. For old sizes 3,4,5 only the identity, either adjacent swap, and the cyclic assignment (5,3,4) qualify. The observed leaf multiplicities (2,0,1) pick the first adjacent swap.

This is not what happens in Q_18. The insertions 13 and 14 merge the old three components, and 15 creates the first cycle there. Q_15 and Q_18 are both connected with cycle rank one; Q_19 has cycle rank two. At n=16,17,18 the unique incoming edges are 9–16, 8–17, 7–18, irrespective of keeping or skipping the intermediate vertices, so the same leaf instructions have different topological meaning on the two bases.

## 2. A square has two independent edges until its mixed term says otherwise

Take the 7-edge packet consisting of the original size-four and size-five paths. Take the one-edge packet 8–17. On the held vertex set [1,12] ∪ {17}, retaining only the edges in the selected packets, the Gray order (0,0),(1,0),(1,1),(0,1),(0,0) gives literal edge counts 0,7,8,1,0. This realizes the normalized mod-11 defect word as a graph edge-count word, not a conjugacy of the cube and graph dynamics. The common algebra is the zero mixed correction 8−7−1+0. The 7 here counts edges of the two specified paths; the 8 counts edges of those same paths with one leaf appended.

The first contrasting square among the four optional sites 16,17,18,19 uses 17 and 19. For x_j marking inclusion in either Q_12 or Q_15 as the base, the exact formulas are

    E = E_base + x16+x17+x18+x19 + x17*x19,
    beta_1 = beta_base + x17*x19.

Indeed the only edge between the four optional labels is 17–19, with sum 36. Each option independently adds one vertex and one edge to the base (19 attaches at 6). The extra 17–19 edge lies within one existing component in both charts and creates a cycle. In the leaf-only chart the resulting cycle is 8–1–3–6–19–17–8. At the 17/19 corners the excess edge counts in Gray order are 0,1,3,1,0 and the mixed correction is +1. Cycle rank erases both linear terms, leaving 0,0,1,0,0. This is the corresponding test to apply to a two-move tournament report: measure all four corners, not just the two moves at the old board.

## 3. 30240 tests two gates beyond the universal cube modulus

Both integers have decimal digit sum 9 and v_3=3, but their invariants differ:

    10800 = 2^4·3^3·5² = 5·2160,  sigma(10800)=38440
    30240 = 2^5·3^3·5·7 = 14·2160, sigma(30240)=120960=4·30240.

Thus the latter is quadruply perfect and both are Harshad. The former is the largest modulus for which independent cubing preserves every primitive Pythagorean triangle. For any one triangle the closure criterion at 30240 is exactly 8|b and 7|ab, by the defect −3(abc)². The hypotenuse is nonzero mod 7 since −1 is nonsquare. The two gates on the odd-t consecutive-hypotenuse branch are t=±1 mod 8 and t=0,±1 mod 7; their intersection is t∈{1,7,15,41,49,55} mod 56, or 3/14 of odd parameters. In particular the 3 and 5 landmarks fail, whereas 15 and 7 pass: it is not the Moore admissibility test.

A failed gate never heals at a later positive cube iterate. At 7 a nondegenerate normalized square pair must be {4,4}; it becomes {1,1} and stays there, with normalized defect 1. At 32, if v_2(b)=2, then for any q=3^k with k≥1 the odd-power factorization gives v_2(c^(2q)−a^(2q))=v_2(c²−a²)=4, whereas v_2(b^(2q))=4q>4. Contrast the persistent 30240 gates with the four-phase return mod 11. The useful general distinction is between an independent edit, a mixed correction, and an obstruction that cannot be repaired by waiting for another phase.
