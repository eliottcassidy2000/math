# Rigidity of optimal noisy leaf banks on biregular and incidence masks

The [open-packing law](https://github.com/eliottcassidy2000/math/blob/2f04b0b2af9d119568bafc003a6f8f41624d2f4b/research/heraclitus_sparse_two_star_noisy_odd_distance_open_code_law_20261215.md) determines the minimum budget and gives a two-weight optimum in a regular support mask. Here the budget extends to **biregular** support, and under mild hypotheses **every** optimum is forced to have the indicated weights. This is the added-noise, fixed **leaf-only** model: the candidate is a support edge and a query tests if one specified leaf is an endpoint, with multiplicities allowed. It does not grant noisy cross-edge tests or claim a result for the earlier spent-lie model.

For a bipartite candidate mask, on each shore form the conflict graph \(H\): two distinct leaves conflict precisely when they share a support neighbor. Write \(D=2e+u+1\ge2\) for required distance, \(n\) for the total leaves, and \(\alpha_L,\alpha_R\) for the two conflict independence numbers. Assume each conflict graph has a **positive fractional perfect matching**, meaning every conflict edge receives strictly positive mass and the masses incident to any vertex sum to one. For context on fractional matchings see [Choi et al.](https://dwest.web.illinois.edu/pubs/fracmat.pdf); the proof here uses just that explicit mass condition. Every biregular support mask with both degrees at least two qualifies: count the shared support-neighbor multiplicities of the conflict edges, then divide by the common weighted conflict degree on that shore. The two weighted degrees need not agree with each other.

The exact minimum remains \(sn\) for \(D=2s\) and \((s+1)n-\alpha_L-\alpha_R\) for \(D=2s+1\), \(s\ge1\). If no conflict component is bipartite, then:
* At even distance the **only** optimum is multiplicity \(s\) everywhere.
* At odd distance **every** optimum has weights \(s,s+1\), with the low leaves on each shore exactly an independently chosen maximum independent set. In particular, for biregular support with both degrees at least three these conclusions apply: every conflict vertex is in a triangle.

## Equality via deficit layers

A conflict edge \(xy\) forces \(w_x+w_y\ge D\), since it compares two candidate edges sharing their other endpoint. For even \(D=2s\), sum with the positive masses. Equality forces \(w_x+w_y=2s\) on **every** conflict edge; an odd cycle forces \(w=s\), and connectedness propagates this. A bipartite component may instead alternate \(s-\delta,s+\delta\), subject to the disjoint-candidate checks. The uniform solution always works because disjoint candidate edges differ in four leaves.

For odd \(D=2s+1\) work on one shore. The low set \(U=\{x:w_x\le s\}\) is independent. For integers \(t\ge1\), define
\[
 A_t=\{x:w_x\le s-t\},\qquad B_t=\{x:w_x\ge s+1+t\}.
\]
Every conflict neighbor of \(A_t\) belongs to \(B_t\). The mass condition gives \(|N(A_t)|\ge |A_t|\). Layer summation therefore gives
\[
 \sum w_x=(s+1)|H|-|U|+\sum_{t\ge1}(|B_t|-|A_t|)
 \ \ge\ (s+1)|H|-\alpha(H).
\]
Both shores attain it simultaneously with only \(s,s+1\): disjoint edges have distance at least \(4s\). Equality forces \(U\) maximum and \(B_t=N(A_t)\) with equal cardinality at each nonempty level. All the incident mass at \(N(A_t)\) is then already used by edges to \(A_t\). Since masses on edges are positive, there are no edges within \(N(A_t)\) or out of \(A_t\cup N(A_t)\). Thus sufficiently low weights occur only on entire bipartite conflict components: on each such component with a nonzero deficit the weights alternate \(s-\delta,s+1+\delta\) with a constant \(\delta>0\), by the nested layer equalities. One must still test distances of disjoint support edges if using these unusual alternating weights. In the absence of bipartite components there are no such weights at all.

## Exact counts in two arithmetic incidence families

Use \(\mathbf F_q\) and vector rank \(d\ge3\) with both support degrees at least three.

* **Projective points versus hyperplanes.** There are \(v=(q^d-1)/(q-1)\) on each shore. Two points share a hyperplane and two hyperplanes share a point, so both conflict graphs are complete. An odd-distance bank costs \(2v(s+1)-2\), and exactly \(v^2\) named multiplicity arrays attain it (one low point, one low hyperplane). The affine/coordinate information needed by earlier [projective transfer guards](https://github.com/eliottcassidy2000/math/blob/01689ee7015c60827a340f47f0202246a3a251ba/research/projective-point-hyperplane-multiplication-exact-local-guards_20261215.md) is a different problem: this count uses only pairwise conflict, not the multiplication tensor.
* **Affine points versus affine hyperplanes.** There are \(q^d\) points and \(qv\) hyperplanes. The point conflict graph is complete; the hyperplane conflict graph is complete multipartite with parts the \(q\)-element parallel classes. Consequently an odd-distance bank costs \((s+1)(q^d+qv)-(q+1)\), and exactly \(q^d v\) named arrays attain it: one low point and one entire parallel class. The earlier [truthful incidence contrast](https://github.com/eliottcassidy2000/math/blob/1053a75d5dc970c57ce92e5167d998e7093f2176/research/ramanujan_sparse_star_repair_mixed_hamming_lee_perfect_masks.md) has a different objective; this is a classification of noisy weights, not a transfer from the truthful optimum.

For example \(q=2,d=3,D=3\) gives 26 reads in 49 projective arrays, and 41 reads in 56 affine arrays. At even distance each family has exactly one cost-minimizing multiplicity array. Counts do not distinguish read permutations of the same array.
