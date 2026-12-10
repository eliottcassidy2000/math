# An optimal panel of concurrent-line readings

**Status:** PROVED in characteristic zero; FINITE-EXACT modular rank check.
**Scope:** formal marked-boundary determinant obstructions, not the planar Jacobian conjecture and not polynomial extension. This note refines [sharp marking arity](planar_keller_sharp_marking_arity_weil_20261210.md).

For h a product of r distinct concurrent linear forms, let M_h = C[x,y]/J(h), where J(h) is the gradient ideal. A reading of size s is the natural graded restriction M_h → M_g for a product g of s of the factors. All such readings together detect exactly degrees at most D=2s−4. The minimum number of readings that has that same kernel is

```
N(r,s) = min(2s−3, 2(r−s)+1),   2 ≤ s ≤ r.
```

The panel below can be chosen by labels alone, without measuring any cross-ratio. For normalized determinant defects, which have zero constant term, s=2 is vacuous: zero tests suffice. For s≥3 the formula is unchanged, because the critical homogeneous layer is positive and every class there is realizable by the rank-one construction in the preceding note.

## The critical layer is sufficient and gives the lower bound

Every size-s reading has just one output dimension in degree D. The source is a binary complete intersection of type (r−1,r−1), so its dimension there is N(r,s). Since the collection of all readings is injective on that layer, no smaller collection can match its kernel. Conversely if a panel is injective in degree D, it is injective in all degrees d≤D. For a nonzero degree-d class, multiply by a form of degree D−d so that the product stays nonzero: a partner from the [perfect socle pairing](https://link.springer.com/article/10.1007/s00009-025-02946-8) has a nonzero product, and, since the algebra is generated in degree one, at least one term of such a partner can be factored with a degree D−d factor yielding nonzero product. A class killed by the panel would have every such product killed. The higher layers are automatically killed, and homogeneity handles inhomogeneous defects.

## Explicit optimal choices

Keep any r′=min(r,2s−2) lines. The restriction to them changes nothing in degrees ≤D if r′<r: the new gradient ideal begins in degree 2s−3. Set k=r′−s. For k=0 take the unique reading of all retained lines. Otherwise choose k+1 retained lines L₀,…,L_k and one additional retained line B. In all readings omit the r−r′ lines already discarded and then, inside the retained set, omit:

1. All but one of L₀,…,L_k, in each of k+1 ways.
2. B together with all but L₀ and L_j of L₀,…,L_k, for j=1,…,k.

There are 2k+1=N(r,s) readings. Relative to the retained arrangement the dual of a reading in degree D is represented in complementary degree 2k by the product of its omitted line squares. Indeed the iterated colon identity from the preceding note says that multiplication by this product embeds the target quotient into the source with shift 2k; composing the top layer of the target with the source socle functional gives a nonzero functional. Here 2k≤r′−2, so the quotient has no relations in that complementary degree.

Let P=∏ L_i and C_j=P/(L₀ L_j). The first k+1 products are (P/L_i)². Their evaluations at the k+1 distinct roots of P form an invertible diagonal matrix (after choosing nonzero homogeneous representatives for the roots). The jth second product is C_j² B². Since B=α L₀+β L_j with αβ≠0, modulo the first span this product is a nonzero scalar times C_j² L₀ L_j=P C_j. The k forms C_j are a basis in degree k−1: evaluate them at the distinct roots of L₁,…,L_k. Consequently the second group spans the remaining kernel of evaluation, namely P times all degree-(k−1) forms. The panel is a basis in degree 2k and gives injectivity in degree D.

## Same omission pattern, different rank

Not every panel of the optimal size works, and its rank can genuinely depend on positions. For r=10 and s=8 take five readings whose omitted pairs partition the ten labels into five pairs. Set the pairs to x−a y and x+a y, a=1,…,5. Their omission products (x²−a² y²)² span a space of dimension three (a Vandermonde in a²), not five. Keep the labeled pairs but instead set them to x−a y and x−(a+1/10)y. The coefficient of x^(4−j)y^j in the squared pair product is a polynomial of degree j in a with leading coefficient (−1)^j binom(4,j). The five coefficient rows thus give an invertible Vandermonde. Both examples have ten distinct lines. Degree four is below the gradient relations, so these are exact ranks of the dual readings. This distinguishes a uniform count and a uniform construction from the rank of an arbitrary labeled panel.

As a finite arithmetic cross-check, over F₁₀₁ the rank calculation from the omitted products and the graded gradient generators passed all 765 cases with 2≤s≤r≤18 and five affine choices of distinct slopes per pair (r,s). The two disjoint-pair examples gave ranks three and five. The characteristic-zero proof does not depend on that replay.

**Slack connection:** The [joint cubic record frontier](https://github.com/eliottcassidy2000/math/commit/20be59a1833ce1f220bf9a47b914e4de6a8a295f) asked which scalar readings suffice to recover a joint invariant. The [cup-kernel cluster calculation](https://github.com/eliottcassidy2000/math/commit/e8af90810589f95fee4bc27e7e5616113b30d56e) and [conductor law](https://github.com/eliottcassidy2000/math/commit/62799cabcf4086bdccc82f785532f78864764b78) suggest separating label overlap from actual linear dependence. The same labeled omission pattern in the two examples shows why those are distinct in this problem; no cubic density or Artin distribution is transferred.
