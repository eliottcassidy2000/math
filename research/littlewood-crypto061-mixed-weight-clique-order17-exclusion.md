# 061: Mixed weighted-clique defects at order17 all excluded

Scope: [000061-ring-lpn-search-to-decision](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000061-ring-lpn-search-to-decision) is cryptographic; manifest only inspected. Independent tournament and spectral geometry, continuing [060](https://github.com/eliottcassidy2000/math/commit/3d1ef812d6107d0c2a51a2bf1387857e634f3e9d).

For the order17 maximum-diamond conjecture, every possible improving canonical Gram defect which is a disjoint union of uniformly weighted cliques, with weights allowed to differ by component and even to be negative, is impossible. This strengthens 059 (unweighted regular components) and 060 (one common weight) in a directly checkable finite class.

## General positive-weight structural lemma
Let m=n−2; H components are cliques of sizes h_i, positive weight w_i (isolates count degree0). On a component-constant vector the diagonal contribution to G is d_i=m−4w_i(h_i−1). On the orthogonal complement its contribution is μ_i=m+4w_i>m. On the constant frame G=D+vv^T with v_i=√h_i. Group equal d_i. The r active secular roots are simple and strictly interlace their distinct poles d_i≤m. All but the largest root lie ≤m, so they cannot equal any μ_i>m and cannot coincide with inherited d_i. Skew Gram positive roots must have even multiplicity while zero is simple; consequently r≤2. As before r cannot equal1, so it is exactly2, with one negative d_i component and all others having the same positive d_i. Thus any such positive weighted clique defect has exactly TWO distinct weighted component degrees (the weights themselves need not agree). This is a strong algebraic restriction beyond degree-size census.

## Exhaustive finite order17 proof with negative weights allowed
At n17 cost≤24, each component of size v≥2 and uniform integral weight w≠0 has e=C(v,2)(2w²−w). It has nonconstant Gram eigenvalue 15+4w; if this is negative it is impossible. Thus filter by 15+4w>0 and e≤24 (zero cannot occur since 15 mod4 is3). There are 14 admissible component types. On its constant direction the resolvent of 15I−4H contributes v/(15−4w(v−1)). Deduct v/15 to remove isolate baseline.

The exact rational multiset recursion of 059 applied to (v,w), summing component costs and sizes≤17, traverses 1068 nodes. The sole hit of the singularity target −32/15 has size3 weight2, size4 weight1, plus10 isolates, total cost24. It would give K=702. Explicit check: its constant poles are −1,3,15; weights v² on the three active indicator groups are 3,4,10. This rank-one update indeed has a zero root. The other secular root between3 and15 is strictly inside that interval (three distinct poles, positive rank-one update), hence simple. It cannot coincide with any inherited pole (−1,3,15), nor either within-clique eigenvalue 23,19. It contradicts the even multiplicity of every positive skew Gram eigenvalue. This excludes the only candidate.

Reproduction:
```
for v=2..17:
 for w=-6..6 excluding zero:
  e=choose(v,2)*(2*w*w-w)
  if 15+4*w>0 and e<=24:
   types.add((v,w,e,v/(15-4*w*(v-1))-v/15))
walk(i,V,b,S):
 if S == -32/15: output choices
 for j>=i with V+v_j<=17 and b+e_j<=24:
  walk(j,V+v_j,b+e_j,S+delta_j)
walk(0,0,0,0)
```
Weights outside ±6 cannot meet budget (even at v2). Fractions compared exactly.

## Dictionary
The scalar local determinant-glue condition permits two different weighted tetrahedral patches here, yet the named spectral multiplicity kills them. This is a concrete relative to the user's earlier S-unit sign-wall repairs, degree2/3 Moore split, and weighted staircase cliques. It illustrates that exact scalar height alone is not sufficient for the skew object, as the peer's phase-vs-free torsion models also show. Remaining n17 counterexample requires at least one non-uniform or nonclique defect component; the unrestricted bracket is still 700..706.
