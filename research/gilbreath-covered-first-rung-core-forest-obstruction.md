# A fully covered improving first-rung bank must have a cycle in its high core

Let both shores have even size s≥4. Require at least 2s−1 queried edges across every cut odd on both shores. Suppose every vertex touches a cross read and the total cross count is s+t with t<s. Then **an acyclic high-to-high cross core cannot improve the exact s-cross incumbent**, regardless of its number of edges. In fact it suffices that the subgraph obtained by deleting all active A vertices from the high core is acyclic. Thus a surviving bank needs an alternating cycle of length ≥4 avoiding the centers that supply positively marked leaves.

## Degree and marked-incidence setup

Use the [active-center bounds](https://github.com/eliottcassidy2000/math/blob/b5a9d9da994cfad815934d893620a1f15adac06b/research/gilbreath-first-rung-covered-no-small-mixed-core.md). Both shores have cross leaves, and the mixed pair cut implies that all leaves with positive omission degree lie on one shore, say B. Let a,b denote the counts of high vertices (cross degree c≥2) on A,B. A high A vertex is active if it has a B leaf neighbor with positive internal omission degree. Let m be the number of inactive high A vertices. Let H count high-to-high cross edges and Q the number of those incident with active A vertices. The residual core F uses m+b vertices and has H−Q edges. Count as exceptional the leafless high vertices whose internal omission degree equals c−1 (the extra unit above c−2). Let E be their total count, and D the count of missing internal edges.

For clarity, the two active-center inequalities are
```
2(D−t) ≤ a²−b+E−Q,
2(D−t) ≤ s−2a−2b+H+E−m−Q.
```
Indeed if r=a−m is the active count and U the sum of active internal omission degrees, the sharper underlying bound is 2D≤2t−a−b+2r+U+E−Q: each inactive high vertex contributes at most c−2 before its exceptional unit, and the positive leaves of any active center occupy at most c minus its high-core degree sites. Then use U≤r(a−1), or U≤t−a−r (each active center must save a degree unit for a positive leaf), and a+b=s−t+H.

## Why the residual cycle is necessary

Assume F is a forest. Its nonempty vertex set gives H−Q−m≤b−1. Also **E≤b−1**. To see this, split E into E_A and E_B by shore. If E_A=0, at least one high B vertex has an A leaf, so E_B≤b−1. Otherwise all E_A vertices occur in F, and each has at least two neighbors among the b−E_B nonexceptional B vertices: exceptional vertices cannot meet across, by the mixed pair cut. The subgraph of F on these two sets is still a forest. Its edge count is at least 2E_A and at most E_A+b−E_B−1, giving E_A+E_B≤b−1.

Let R be maximal with R(R+1)≤s. The [s-cross incumbent](https://github.com/eliottcassidy2000/math/blob/3ebb6fdf4871f5d067acb2af5aa4bcdc7afa7d8e/research/gilbreath-first-cross-rung-exact-minimum-cross-budget.md) has cost s²−M with M≥binomial(R,2) and M≥s/2−R−1. If a<R, the first inequality gives 2(D−t)≤a²−1≤R(R−1). If a≥R, the second gives 2(D−t)≤s−2a−2≤s−2R−2. Thus D−t≤M either way. The queried total is s²+t−D, so it cannot be cheaper.

The same proof retains a quantitative defect: if the residual core F has cycle rank g, each forest edge bound loses at most g, so E≤b−1+g and H−Q−m≤b−1+g. An improvement always needs g≥1. More precisely, in the first branch a<R it requires g≥2M+3−a²+Q, and in the second branch a≥R it requires g≥M+2+a−s/2. These bounds are necessary only. The cross-isolated case and t≥s remain separate.
