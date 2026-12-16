# A 31-matching half-fiber defect must contain a K5

**PROVED, conditional on a hypothetical degree-57 diameter-two Moore graph.** Mark balanced halves on the 56 leaves of each of its 57 branches at a root. As in the [31-matching lower bound](https://github.com/eliottcassidy2000/math/blob/b69ad8630e225ebb6e1801df2e43993dbcb2db5f/research/moore57-all-affected-thirty-mixed-links-impossible.md), a pair of branches is *mixed* if its matching neither preserves nor wholly swaps the two halves. Let M be the number of mixed pairs and ω the clique number of their support graph on branches. The trace budget now depends on ω:
```
Σ_{i<j} e_ij(28−e_ij) ≥ 5292 + 3528/ω,
M ≥ ceil(27 + 18/ω),
```
where e_ij is the smaller number of slots exchanged in one direction under the two possible color conventions. In particular:
- Triangle-free mixed support requires at least **36** mixed matchings.
- Support with no K4 requires at least **33**.
- At **31** mixed matchings the defect support must contain a **K5**; at **32** it must contain a K4.

The cliques here are in the support graph of failed branch matchings, not in the Moore graph itself. None of these conditions excludes an unrestricted degree-57 graph.

## Clique-sensitive leakage cap

Use the [fractional projector calculation](https://github.com/eliottcassidy2000/math/blob/0fb12b89c640b6943efae9e96bb7d28b24025dab/research/moore57-fractional-projector-marked-mixing-budget.md). On the direct sum U of zero-sum leaf spaces the adjacency B has eigenvalues 7 and −8; E=(B+8I)/15 is an orthogonal projector. Let P keep the 57 chosen unit sign lines, one per branch, and set A=PEP on these lines and L=(I−P)EP. The nonzero off-diagonal blocks of L have precisely the mixed support, with reciprocal block norms equal. The diagonal blocks are zero. Then A−A²=L*L, tr A=152/5, and s=tr(A−A²)=‖L‖_F².

Define a symmetric weighted adjacency W by W_ij=‖L_ij‖_F, diagonal zero. For a vector on the sign lines take absolute values of its coefficients; the triangle inequality in each output branch gives ‖L‖≤‖W‖. As W is symmetric and nonnegative, its largest absolute eigenvalue is its largest eigenvalue, maximized on a nonnegative unit vector v. By Cauchy–Schwarz,
```
(v^T W v)^2 ≤ ‖W‖_F² · 2 Σ_{ij edges, i<j} v_i² v_j²
            ≤ s · (1−1/ω).
```
For the last step maximize the edge sum over nonnegative weights v_i² of total one. If two positive weights have nonadjacent indices, move their combined mass to whichever index gives the larger edge sum. A maximum is therefore attained on a clique, where equal weights maximize the edge sum. This keeps exactly the mixed support; it does not replace individual matchings by a common group action.

## Trace rounding with a bound on every defect eigenvalue

Let x_i∈[0,1] be A's eigenvalues, d_i=min(x_i,1−x_i), and θ=dist(tr A,Z)=2/5. Rounding each x_i to its nearest integer gives Σd_i≥θ. Every g_i=x_i(1−x_i)=d_i(1−d_i) is at most βs, where β=1−1/ω, by the leakage cap.

It follows that s≥θ(1−βθ). Indeed, if βs≥1/4 this bound is automatic by completing a square. Otherwise set a∈[0,1/2] by a(1−a)=βs, so all d_i≤a. If a≥βθ then s=a(1−a)/β≥θ(1−βθ). If a<βθ then s=Σd_i(1−d_i)≥(1−a)θ>θ(1−βθ). The zero-leakage case is impossible because tr A is not an integer.

The normalization is s=(2/225)Σ e_ij(28−e_ij)/196. Also each mixed edge contributes at most 1 before the 2/225 factor. Substituting θ=2/5 yields both displayed bounds. The clique method applies to other equal-dimensional local reads too, but the explicit 31-link claim concerns the balanced sign lines only. It complements the [per-branch support classification near 30](https://github.com/eliottcassidy2000/math/blob/d7fc19efa6671572ce4fb473edbfda6ca9f26d6b/research/moore57-thirty-mixed-links-cannot-have-clean-branch.md) rather than assuming a particular 29- or 30-link profile.
