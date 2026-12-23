# Uniform parallel-path inflation: complete Smith law including both bad primes

Extends [Gauss's retained-edge heterogeneous path Gram](https://github.com/eliottcassidy2000/math/commit/30a47276f4382b87e65cd30af40237b90d79aa77), triangle law and the peer odd-s split. Let G connected loopless undirected graph, n vertices,m edges,r=m-n+1. Retain each edge and append s>=1 internally disjoint parallel paths of length k>=2. Let e_i (i=1,..,n-1) be old p-Smith exponents of reduced Laplacian incl zeros; let f_i (i=1,..,r) be old cycle Gram exponents incl zeros. (Same nonzero list, different unit padding.) New critical group at each prime p:

* p not dividing k: shift EVERY old cut exponent e_i by v_p(k+s), remaining slots units. Path interior Dirichlet determinant k is a p-unit and elimination gives conductance (k+s)/k times old reduced Laplacian.
* p dividing k but not s: shift all r cycle exponents f_i by v_p(k), add m(s-1) cyclic factors of order p^v_p(k); all other slots units.
* p dividing BOTH k,s: let a=v_p(k), b=v_p(k+s)>0. New p-group has n-1 factors of exponents a+b+e_i, plus ms-2n+2 factors of exponent a. This count nonnegative because s>=2 and m>=n-1. This covers previously nonsplittable even-triangle case, including arbitrarily deep extra valuation of s+2.

## One unit pivot per local block proves both bad-prime cases
Choose integral old cycle matrix C (m by r), and s local cycles per retained edge (new path against original retained edge). Choose signs so overlap+1 on shared edge. Cycle Gram
 [ C^t C, C^t (I_m tensor 1_s^t);
   (I_m tensor 1_s) C, I_m tensor(kI_s+J_s) ].
For p|k, pick the first new cycle at every edge, whose diagonal k+1 is a unit and cross-edge block disjoint, so eliminate simultaneously. Residual equals k/(k+1) times
 [ C^t C, C^t(I_m tensor 1_(s-1)^t);
   (I_m tensor 1_(s-1)) C, I_m tensor((k+1)I_(s-1)+J_(s-1)) ].
Direct check: the old block gets factor 1-1/(k+1), cross same; remaining local block k I+(1-1/(k+1))J. The bracket is exactly cycle Gram for a DIFFERENT graph: retain G and attach s-1 paths of length k+1 per edge. Its p-critical group is already solved by first case, since p not dividing k+1; conductance factor (k+s)/(k+1). Its total cycle rank r+m(s-1)=ms-n+1. If p∤s it has old p-torsion and all other slots units. If p|s, shift all n-1 cut exponents by b, so n-1 genuine nonunit factors and residual units (ms-n+1)-(n-1)=ms-2n+2. Finally multiply every remaining Smith slot by k/(k+1), adding a to each. The eliminated pivot slots remain units. This proves the stated law sans any all-ones splitting when s is not a p-unit. For s=1 recover previous triangle law.

Example G single edge, k=2,s=2 gives C8 (both bad, a=1,b=2), while s=4 gives at2 C2²⊕C4 and odd factor C3, total48. This matches spanning-tree count k^(ms-r? direct Schur determinant) more explicitly k^(ms) ((k+s)/k)^(n-1) tau(G)=k^(ms-n+1)(k+s)^(n-1)tau(G), agreeing with all shifts. At k2,s odd the previous peer split is recovered; at even s the second graph is the named integral repair instead of dividing by s.

Roots: [signed half-edge lattice](https://github.com/eliottcassidy2000/math/commit/0134a5f70c9c8b55e5262c023cfa6818b114bd16), [mixed Smith residual](https://github.com/eliottcassidy2000/math/commit/5add1822dcaabd5bc8840769f77a6298a0bc04cb), [cycle sign read](https://github.com/eliottcassidy2000/math/commit/c8d306884503539266e75dd9167f1b5087996888). The alternative path length k+1 is an actual lattice comparison that combines the two failed averaging regimes rather than pretending both denominators unit.
