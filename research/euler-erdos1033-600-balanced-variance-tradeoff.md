# A stronger degree-sum versus book tradeoff above Mantel

This extends [the earlier #1033–#600 cubic tradeoff](../05-knowledge/results/heraclitus_erdos1033_600_triangle_degree_book_tradeoff_20261212.md). It applies to all graphs above Mantel, whether or not all their edges are in triangles. It does not resolve the below-Mantel regime of #600.

Let n be the order, m=(1/4+u)n² with u>0, let b be the maximum edge codegree, and suppose every triangle has degree sum at most (3/2−3x)n with x>0. Put a=2x+2√(x²+u). Necessarily a<1, and
```
 b/n ≥ 1/6 + [u+a x²+(a x+2u)²/(1−a)] / [2(1/4+u)].
```
In particular,
```
 b/n > 1/6 + 8x³/(1−4x).
```
This is a strict improvement on 1/6+8x³, and feeds the actual Mantel surplus into the bound when available. For example, maximum triangle degree sum at most 1.464n implies b/n>1/6+0.0000145210.

**Proof.** Let L be the vertices with d(v)≤(1/2−x)n, and write r=|L|/n. Its complement contains no triangle. The Mantel deletion count gives u≤r²/4−xr, hence r≥a. Since the mean degree is (1/2+2u)n, r cannot be 1. Normalize vertex deviations by n; their mean is 2u. If the mean deviation over L is −y, then y≥x and the other side has mean (r y+2u)/(1−r). Consequently the normalized degree second moment V=(1/n)Σ_v(d(v)/n−1/2)² obeys
```
 V ≥ r y² + (r y+2u)²/(1−r)
   ≥ a x² + (a x+2u)²/(1−a).
```
The second inequality uses monotonicity in r and y. The missing term in the earlier estimate was the compulsory compensating excess on the other side, not a new graph restriction. Apply [Bollobás–Nikiforov inequality (8)](https://arxiv.org/pdf/math/0405080): (6b−n)·#triangles ≥ b n³(V+u). Since V+u>0, the coefficient on the left is positive, and #triangles≤bm/3. Cancel b and divide to get the claimed bound.

For the surplus-independent inequality, r>4x gives V>4x³/(1−4x)=z. Also z<1/4 because every deviation has magnitude at most 1/2 and V≤1/4. Hence (u+V)/(2(1/4+u))>2z: after clearing denominators this follows from V>z and (1−4z)u≥0.

The inequality is a weighted two-shore second-moment bound. It quantifies the earlier local book/degree relation without assuming the triangle that maximizes the degree sum contains the largest book.
