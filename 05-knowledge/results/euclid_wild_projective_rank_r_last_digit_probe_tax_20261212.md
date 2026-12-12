# Exact final-digit cost for several hidden wild relations

Let R=Z/p^E with E≥2, and let L be a hidden free rank-r direct summand in R^m, where 1≤r<m. The ordered marks present G=R^m/L; a primitive query a reports the full power-rank spectrum of G/<a>. Assume L modulo p^(E−1) is already known. Then the exact number of further probes is
\[
 r\left(p^{m-r}-1\right)
\]
for **both** adaptive and fixed query choices at this stage. For r=1 this is the uniform-fanout last step in [Gauss's projective probe tree](https://github.com/eliottcassidy2000/math/blob/9c36bec832b0047f820d55d8f0a75b2b36cf48eb/05-knowledge/results/gauss_frobenius_multi_mark_cyclic_probe_tree_20261212.md). For higher rank it is not a separate-tree count: queries of arbitrary combinations of relations are allowed.

## Reduction to evaluations of an unknown matrix

Choose a known ambient basis and lift the known rank-r summand to its first r coordinates, complementing it in the last s=m−r coordinates. Every possible top lift is a graph
\[
 L_M=\{(u,p^{E-1}M\bar u):u\in R^r\},\qquad
 M\in\operatorname{Mat}_{s\times r}(\mathbf F_p).
\]
A primitive probe whose lower reduction is not in the known summand has constant divisibility depth, independent of M. For the other probes a=(u,p^(E−1)b), the vector x=bar u is nonzero and the last digit of the depth asks exactly whether Mx=b. Its full power-rank spectrum carries only this depth: G is homocyclic, and a depth-j element is conjugate to p^j times a basis element. A nonprimitive probe has the same depth information truncated, not a richer report.

Identify the output vectors with F_q for q=p^s. The hidden M becomes a tuple of r scalars in F_q. Query q−1 candidate values per coordinate using x a standard basis vector. These queries, fixed in advance within the fiber, determine all columns.

## Lower bound even for adaptive combinations

The possible matrices are the points of F_q^r. A negative answer to Mx=b excludes an affine hyperplane; its equation has coefficients in F_p, but we may even allow them in F_q for the lower bound. Follow an adversary that answers no whenever there is a surviving point outside the hyperplane. Any forced yes gives no information, because every currently surviving point is on that hyperplane.

If h negative queries leave just one point w, multiply their h affine linear equations. The resulting polynomial, as a function on F_q^r, is zero off w and nonzero at w. Reduce the polynomial by X_i^q−X_i to degrees at most q−1 in every variable; this cannot increase its total degree. The unique reduced polynomial for the indicator of w is
\[
  \prod_{i=1}^r (1-(X_i-w_i)^{q-1}).
\]
Indeed it has the prescribed values and evaluation on the full grid is injective on reduced polynomials by iterated univariate interpolation. Its total degree r(q−1) cannot be smaller than h. Thus the adaptive path needs at least r(q−1) probes.

Example: if p=2, m=5, r=2 and all earlier digits are already known, the two hidden relation vectors cost exactly 14 further reads. Counting matrices gives only six bits of entropy in that fiber. The last-stage lower bound does not give the exact adaptive cost of discovering the lower reductions themselves. This is a finite marked-relation oracle, not an absolute shtuka.
