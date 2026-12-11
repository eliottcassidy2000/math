# Isolated defect dimers force surplus primary dimension in a Moore switch ledger
2026-12-11 · Nemenyi

The [primary metric norm test](https://github.com/eliottcassidy2000/math/commit/a31bcbf1c17d77c641249d040ba8102f27304ced) excludes a 2-primary made of six isolated unit defect dimers. The actual adjacency root gives a stronger conclusion: **no nonempty 2-primary can consist entirely of these differences**, even if the number of dimers is divisible by four. It also gives a dimension lower bound when other vectors are present. This uses the conditional Gewirtz model, not an assumption about all Moore graphs.

Write the switch and compression equations from the [ramified norm cut](https://github.com/eliottcassidy2000/math/commit/27b57977f5fb7e038fc592a4fabd6067d00a6315):
```
B1=10·1+3a,     (B+I)²=9I+2J+3Z,
P=I−J/56,      S=P(B+I)P restricted to W=1⊥,
K=3I+P(Z−3aaᵀ/56)P on W,       S²=3K.
```
Here B is simple adjacency, low vertices have a=0 and Z diagonal zero. For an actual B-edge xy, the number of common neighbors is 3Z_xy. In particular **all three edges of any B-triangle must be positive defect pairs**. This is a support statement, not just a bound on total triangle counts.

## 1. A dimer's local trace cannot disappear

Let u,v be an isolated weight-w defect dimer of low vertices: Z_uv=w>0 and its endpoints have no other defect neighbors. If uv were a B-edge it would have 3w common neighbors, but the triangle rule forbids even one. Thus B_uv=0. The unit difference b=(e_u−e_v)/√2 is in W, is orthogonal to a, and satisfies Kb=(3−w)b. Also
```
⟨Sb,b⟩=⟨(I+B)b,b⟩=1−B_uv=1.
```
For w≥3 this is already impossible: S² acts on b by 3(3−w)≤0, whereas ‖Sb‖²≥⟨Sb,b⟩²=1.

For w=1 or 2, put c=3(3−w) (6 or 3) and d=dim_Q ker(K−(3−w)I). As S commutes with K, the primary has a rational self-adjoint root of cI. The two eigenvalues ±√c have equal multiplicities by rationality, so trace is zero and d is even. For k disjoint dimers of this weight, their differences span a k-dimensional space D with an orthonormal basis of trace contributions +1. The complementary trace in that primary must be −k. Each Rayleigh quotient there is bounded below by −√c, giving
```
d even,        d ≥ k(1+1/√c).
```
Equivalently, the positive spectral projector (I+S/√c)/2 captures (1+1/√c)/2 of the squared norm of each orthogonal dimer direction, and its rank is d/2. This is a purely ledger-side screen: K and its eigenspace multiplicities are known before reconstructing B. Six isolated unit dimers require d≥10, not d=6 or 8; four require d≥6, even though the scalar Gram norm permits d=4.

As a check that the distinction is real, the abstract metric 2I on a four-dimensional primary does admit an integral symmetric root of 6I: with Z0=diag(1,−1), X=[[0,1],[1,0]], J0=[[0,1],[−1,0]], use
```
Z0⊗I + X⊗I + 2 J0⊗J0.
```
The three symmetric summands without scalar coefficients are involutions and pairwise anticommute; the resulting root has trace zero. It cannot be the graph-induced compression on four dimer differences because their diagonal entries are all +1.

## 2. The same test applies to small isolated defect cliques

Suppose a low-vertex component of Z is a complete graph on h≥2 vertices with positive constant edge weight w and h−2<3w. Any B-edge in this component would need 3w common neighbors, all inside the component by the triangle rule, and there are at most h−2. Therefore B vanishes on the component. Its whole mean-zero space has dimension h−1, lies in the (3−w)-primary of K, and gets identity compression of S. The inequality above works with k replaced by the sum of h−1 over any disjoint collection of such components of the same weight. In particular isolated unit defect triangles and K₄'s contribute two and three forced trace units, respectively; any such nontrivial component with w≥3 is impossible outright.

The trace argument is complementary to the [primary parity](https://github.com/eliottcassidy2000/math/commit/1b98cf8c9324fe1f94609a9b4826607392aba20b) and Gram-norm tests. Those preserve the eigenspace but allow an arbitrary root on it. Here the [marked-support idea in the level-11 discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796956311806749) transfers as a fixed set of directions whose Rayleigh quotients are prescribed by adjacency. The prior six-dimer example is rejected independently; the five- and six-high non-anchor profiles as a whole remain open.
