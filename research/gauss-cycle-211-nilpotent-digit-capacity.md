# 211 — Exact prime-digit obstruction for nilpotent Taylor windows

Dec 23, 2026. Sequential pass 3/223. [Source 211](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000211-partition-rank-vs-analytic-rank) differentiates with square-zero symbols, splits Jacobian directions, and measures residual by a count of nilpotent deformations. It notes that zero defect does not imply smoothness in positive characteristic. Read intro, taylor.tex in full, family construction/entropy mechanism, field-extension reduction and consequences. No Lean rerun. Here is an exact classification of what its square-zero test misses, and the more general rectangular windows that detect those terms.

## Theorem

Let K=F_q have characteristic p, let

    R=K[e_1,...,e_d]/(e_1^(s_1+1),...,e_d^(s_d+1)),
    m=(e_1,...,e_d),

with s_l positive integers. Assume q>max_l s_l. For any polynomial f(x_1,...,x_n) over K, the following are equivalent:

1. f(u)=0 for every u∈m^n.
2. f vanishes for all linear jets x_i=∑_l c_il e_l, c_il∈K.
3. Every monomial x^α with nonzero coefficient in f has some digit level j≥0 at which

       ∑_i floor(α_i/p^j) > ∑_l floor(s_l/p^j).

In particular the ideal of identities on m^n is a monomial ideal defined by these digit-level capacity inequalities. The same holds for formal series, since only terms up to total degree ∑s_l can contribute. The implication 3→1 holds without the field-size hypothesis; necessity holds after any extension with q>max s_l. 

### Proof: necessity of the budget

Expand each u_i as a sum of positive-degree e-monomials. Write α_i=∑_j a_ij p^j in base p. Frobenius gives u_i^α_i=∏_j (u_i^(p^j))^a_ij. Each monomial selected from u_i^(p^j) is built from an e-monomial of positive degree and therefore consumes at least p^j in at least one generator. Assign it to one consumed generator. For any nonzero product the total cost assigned to generator l is at most s_l. Thus, considering only items of size at least p^j and dividing by p^j, their total cost is at most ∑_l floor(s_l/p^j). It is exactly ∑_i floor(α_i/p^j). If any inequality fails, x^α vanishes for all nilpotent jets, even nonlinear ones.

### Proof: sufficiency of the budget

Suppose all inequalities hold for α. The items are a_ij indistinguishable copies of size p^j, marked by input i. Pack into d bins of capacities s_l. Greedily place in decreasing powers of p. At stage j, every earlier item has size divisible by p^j; the total remaining capacities measured in p^j-units equal ∑ floor(s_l/p^j) minus the earlier paid units. By the inequality this can fit every size-p^j item, so the algorithm succeeds. Thus there are nonnegative b_il with row sums α_i and column sums at most s_l, allocated without a base-p carry in any row.

Use indeterminate linear jets x_i=∑_l c_il e_l. The selected allocation contributes

    (∏_i multinomial(α_i; b_i1,...,b_id)) ∏_il c_il^(b_il) e^(column sums).

Lucas's multinomial theorem (or expansion by Frobenius digits) says that its coefficient is nonzero precisely because the allocation is carry-free. No other allocation yields that same c-monomial; no other α has its same row sums. In the coefficient of the chosen e-monomial, this c-monomial therefore survives from f. Each individual c_il has degree at most s_l<q, and a nonzero polynomial of degree <q separately in each variable cannot vanish on all K-points, by repeated one-variable interpolation. So some assignment realizes a nonzero linear jet evaluation. This proves equivalence.

## Exact corollaries

For square-zero symbols s_l=1 the test detects exactly the monomials with every α_i<p and |α|≤d. The invisible ideal is (x_1^p,...,x_n^p) + (x_1,...,x_n)^(d+1). This explains the source's example x² in characteristic two without relying on any heuristic about curvature.

For equal caps s=p^a−1 and q≥p^a, a monomial with any α_i≥p^a is always invisible. Otherwise the exact minimum number of jet generators is

    d_min(α;a) = max_{0≤j<a} ceil( ∑_i floor(α_i/p^j) / (p^(a−j)−1) ).

This prices actual selection on the digit staircase rather than total degree alone.

Example: characteristic two, cap 3, x₁²x₂²x₃². Its total degree six fits the total capacity of two bins, yet both bins hold only one size-two item. Three generators are necessary and sufficient. At cap p−1 (and field at least p), every monomial of total degree ≤p−1 can be seen, but x^p remains invisible until the cap reaches p. If one uses every cap and enough generators, every nonzero formal germ over K is detected after finite extension: choose a nonzero monomial, a cap p^a−1 at least its largest exponent, and enough generators. No infinite jet tower is identified with an actual arithmetic shtuka.

## Application to the source's Taylor residual

The source's formal coordinates (g,w) leave a residual κ(w) after the Jacobian part. Its square-zero defect only tests the image modulo the above invisible ideal. A higher rectangular jet detects the pure Frobenius terms as well as mixed terms with carries, once the digit capacities allow them. This gives a precise answer to where one may preserve the low-degree multilinear receipt yet lose entire nonlinear layers. It does NOT improve source 211's quantitative partition rank bound directly: its deformation entropy estimates depend on the original square-zero algebra, and would need to be reproved for these windows.

Three historical roots:
- [November Ferrers seam rigidity](https://github.com/eliottcassidy2000/math/commit/13fc6fc910bc80dc7058f48e0436a520174369ff) counts actual cross-board flips; the new theorem similarly replaces an aggregate size with each level's legal capacity, without identifying the two costs.
- [Petersen/golden frieze sign certification](https://github.com/eliottcassidy2000/math/commit/20ed23a0d7bb7ea6c1542d827168c5f0fe08d5c1) distinguishes the two roots and the ramified p=5 coincidence. Here characteristic p distinguishes all pure p-powers from their visible mixed derivatives by an exact obstruction.
- [March numbers-as-dimensions/Bott notebook](https://github.com/eliottcassidy2000/math/commit/4d2b9742bd8c1814a6ba8786585a59b0d46d3280) treats dimensional growth as additional independent comparisons. The formula for d_min supplies one rigorous such count: new jet generators are needed only when a particular base-p digit capacity fills.

This is an elementary local jet identity theorem motivated by 211, connecting the old square-zero repair and Ferrers carry work; not an absolute-shtuka construction.
