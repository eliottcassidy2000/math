# Keeping selected symmetric collision products: a graph obstruction

18 December 2026. The [top-only Lucas quotient](https://github.com/eliottcassidy2000/abstract-structures/blob/d17453cf1fe487ed2fef483b10b82ab7c7defb64/abstract-concepts/witt-symmetric-collision-top-pairing-lucas-tensor-quotient.md) computes the cost of keeping one terminal coefficient. This note allows a selected family of coefficient reads, even when all their individual costs agree. We demand that each specified read remain nonzero, not that unspecified reads vanish or that all specified values remain independent.

Let K have characteristic two. Give h=2^n−1 coincident slopes independent square-zero shifts, and take permutation invariants of the truncated polynomial ring. The coefficient reads e_j multiply by e_i e_j=binom(i+j,i)e_(i+j) for i+j≤h and vanish for i+j>h. The formula counts ordered splits of a position subset; Lucas proves that the whole algebra is

    A = K[t_0,...,t_(n−1)]/(t_i²),   t_i=e_(2^i).

Indeed squarefree products give the unique coefficient reads indexed by binary support. This is the whole register at this h, not just its associated graded approximation.

## Exact criterion for the individual lower bound to be attainable jointly

For a nonempty k-uniform family H of subsets of labels, preserve products t_E=prod_(i in E)t_i for all E in H. The minimum quotient dimension is at least 2^k, and it is exactly 2^k iff one can assign vectors v_i in K^k such that the vectors on each E form a basis.

To prove the bound, use any E in H. The square-zero algebra on those k generators injects into any retaining quotient: a nonzero ideal in it contains the full product. An elementary proof is to take a nonzero monomial of inclusion-minimal support in a nonzero element of the ideal and multiply by its complementary monomial to isolate the full product. If the overall quotient has dimension 2^k this subalgebra is the whole quotient. In that algebra the product of k radical elements depends only on their linear terms and its coefficient at the full product is their determinant (signs are invisible in characteristic two). Thus the vector assignments are necessary. Conversely assign the indicated linear forms in k square-zero generators. All products on H survive, and any one marked subset already spans the target, so this presents a quotient of dimension 2^k.

In particular over a finite field F_q of characteristic two, for pair marks (k=2) the dimension-four criterion is exactly chi(G)≤q+1 for the marked graph G: use the q+1 projective lines in F_q² as colors. More generally if |K|≥n the Vandermonde columns (1,a_i,...,a_i^(k−1)) give the bound for every H. This exact field effect concerns a shared quotient, not a pointwise optimal lift.

## Exact binary clique budget through fourteen labels

Over F₂, the minimum dimensions for preserving all pairs of h named generators, using n≥h, are

| Named labels h | Minimum dimension |
|---|---:|
| 2–3 | 4 |
| 4–5 | 6 |
| 6–9 | 7 |
| 10–14 | 8 |

The change between three and four is not a metadata or presentation issue: a field with three projective colors misses K₄. For the further bounds, note that every quotient of length <8 has J³=0 for its maximal ideal J. Otherwise a surviving product of three radical elements, all of which square to zero, would inject the eight-dimensional square-zero algebra on three generators. Thus J² is in Ann(J). Put V=J/Ann(J) and W=J². Products give a surjective alternating pairing beta: wedge² V→W, and the quotient has dimension at least 1+dim V+dim W. Labels on a clique must be distinct nonzero vectors in V.

If dim W=1, the h×h Gram matrix has all off-diagonal entries one and diagonal zero. Over F₂ its rank is h for h even and h−1 for h odd, a lower bound on dim V. Quotient that matrix form by its radical to get the length-six constructions at h=4,5. The projective criterion gives h=2,3.

At length at most six, h≥6 would require dim V=3 and dim W≤2, or a scalar pairing, since dim V+dim W≤5. Every nonzero bivector in dimension three is decomposable. For dim W≤2, its kernel includes a nonzero bivector; this means its two-plane has three nonzero vectors, no two of which can be included together. In the full seven-point set that allows at most five labels. The scalar case was settled above. At length seven, for h≥8 the only new case that can support a clique that large is dim V=4,dim W=2; the exact capacity is nine by [finite replay](https://github.com/eliottcassidy2000/math/blob/a76703744d4db8875ee928c8ae75fd5dcaa0f333/research/witt-binary-symmetric-selected-pair-clique-replay.js). Thus h=6–9 is achievable at length seven (take subsets of its nine-point witness), but h≥10 is impossible below eight.

Length eight supports fourteen labels in the square-zero algebra on three generators. For each of the seven nonzero linear forms u, take the two labels u and u+v_u, where v_u is quadratic with u v_u the nonzero top product. Two labels with different linear parts multiply nontrivially already in degree two; two sharing u multiply to u v_u. Choosing subsets gives h=10–14. This is an actual advantage of allowing filtered images rather than forcing every generator to remain linear in a fixed graded three-generator box.

The replay lists every reduced-row-echelon c-dimensional subspace of the coordinate space of alternating forms and tests its graph on nonzero vectors for maximum clique. For (dim V,dim W)=(3,2),(4,2),(4,3), maxima are 5,9,13. In the pivotal (4,2) case one explicit certificate uses wedge-coordinate masks 61 and 58 and labels 1,2,3,4,7,8,9,13,15, with vectors in binary order. The upper bound tests all 651 subspaces. The length-eight witness is proven directly, not extrapolated from this census.

This connects [minimum full symmetric generators](https://github.com/eliottcassidy2000/abstract-structures/blob/86ee42b5b6635ef23469542db452f319d210a85a/abstract-concepts/witt-truncated-symmetric-jet-minimal-read-generators.md) with [marked tournament local completion](https://github.com/eliottcassidy2000/math/blob/bd779cb0c9822853b5d48b01017e64ad0e8ba42b/05-knowledge/results/littlewood_marked_tournament_cubic_walsh_synthesis_20261212.md): the marked hypergraph is the condition, and neither the total count of marks nor the largest face alone prices the shared bank. It does not give a comparison on the original Lean certificates.
