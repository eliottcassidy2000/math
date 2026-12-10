# Flat connections invisible at every finite precision: gauge mismatch and nonsplit lines

This follows [Euler's invisible unipotent gluing](https://app.slack.com/archives/C0CR5PHT4LR/p1796910999195409) in the [integral curved Habiro lift](https://github.com/eliottcassidy2000/math/commit/4e9d2f3b8245f8343c70add0c83fda651a87b701). An ordered product of elementary gauges gives a short construction at all unipotent lengths. More generally a nonabelian inverse-limit obstruction classifies **all** flat connections on free modules that are trivial at every finite precision. There are even nonsplit **rank-one** examples without fixing any frame. These are calculations in the explicit curved model, not a comparison with Scholze's actual chart.

## A pointed-set classification in any finite rank

Let R=lim R_N be the integral curved ring, R_N=R/p^N. Write d for its explicit continuous logarithmic differential and let H_N^0=ker(d:R_N→Ω¹_log(R_N)). Fix rank r. The isomorphism classes of integrable connections on R^r that are gauge equivalent to d over every R_N are naturally the pointed set
$$
 \varprojlim{}^1_N\operatorname{GL}_r(H_N^0).
$$
Here the nonabelian lim¹ means sequences c_N∈GL_r(H_N^0) modulo c_N↦a_N⁻¹ c_N·red(a_(N+1)), with a_N horizontal invertible matrices. This is the usual [nonabelian inverse-limit orbit construction](https://www.jmilne.org/math/articles/2004cP.pdf#page=5); the classification in this model is direct.

Write a connection d−H. Choose an invertible horizontal frame G_N at level N, so dG_N=H_N G_N. The relative mismatch c_N=G_N⁻¹ red(G_(N+1)) is horizontal. Frame changes give exactly the displayed equivalence, and an integral gauge does not alter the class. Conversely, given c_N, start with G_1=1 and recursively lift G_N c_N to G_(N+1) in GL_r(R_(N+1)); such lifts exist because the reduction kernel is nilpotent. Set H_N=dG_N G_N⁻¹. Horizontal c_N make these H_N compatible, so their inverse limit is an integral flat H. If two systems have the same mismatches after horizontal frame changes, the quotients G'_N G_N⁻¹ are compatible and define an integral invertible gauge. The argument applies unchanged to strict upper-unipotent gauges and connections. All continuity here is that of the finite matrices over the support-cut rings and the inverse limit.

## Ordered-product construction of long unipotents

For prescribed first-superdiagonal invisible 1-forms α_i, use [the valuation-layer normal form](https://github.com/eliottcassidy2000/math/commit/fa83df72df10a96eef848b80c680baa24e59b2e2) to write α_i=Σ_(j≥0) dA_(i,j), each dA_(i,j) divisible by p^j and each A_(i,j) individually admissible. For height j put U_j=1+P_j with only first superdiagonal entries A_(i,j), and set G_N=U_0 U_1···U_(N−1) over R. Each U_j is invertible by a finite sum, and dU_j is divisible by p^j. Define H^(N)=dG_N G_N⁻¹. The differential product rule gives
$$
 H^{(N+1)}-H^{(N)}
   =G_N(dU_N)U_N^{-1}G_N^{-1}\in p^N\Omega^1_{\log}.
$$
Thus H^(N) converges p-adically to one flat H, regardless of whether the gauge products converge. Modulo p^N the connection is trivialized by G_N. On the first superdiagonal, conjugation by unipotent matrices is the identity modulo the square of the strictly upper-triangular ideal, so the desired entries are exactly α_i. This is another construction of Euler's defining systems, with no ordering cases inside a chosen tuple of heights.

## Nonsplit free lines, even without a framing

For a sequence a=(a_0,a_1,…)∈∏Z_p let
$$
 \omega_a=\sum_{j\ge0}p^j a_j u^{-p^j}\,d\log u.
$$
This form is closed. At each finite precision only finitely many terms survive and their primitive is the corresponding finite sum of −a_j u^(−p^j). Consider the line connection d−p²ω_a. It is trivial at every R_N: take the exponential of p² times this finite primitive and reduce. The p-adic exponential converges in R (also for p=2 at this depth), and differentiation commutes with it.

Suppose two such lines differ by an integral gauge g∈R^×. Then dlog g=p²ω_(a−a′). Its t-coordinate says D_t(g)=0. Since the coefficients are torsion-free over Z_p, this forces g into the b=0 row; its inverse lies there too by Leibniz, or by applying D_t to g⁻¹. This row is lim_N (Z/p^N)((u)). Its reduction modulo p is F_p((u)), so choose a lift of the leading monomial times the entire positive unit series of g mod p:
$$
 g=u^d h_+(u)(1+p z),\qquad h_+\in\mathbb Z_p[[u]]^\times,
$$
with z in the row. The first two factors have only constant or positive exponents in their log derivative. The last contributes the exact differential d log(1+pz) from the convergent p-adic logarithm (valid for 1+pz also at p=2). Project to negative exponents. If p²ω_(a−a′) is that projected log derivative, its primitive at u^(−p^j) is necessarily −p²(a_j−a′_j). Such a negative row belongs to R only if a_j−a′_j→0 p-adically. Conversely if the difference tends to zero, that negative row is admissible and its p²-exponential gives a gauge. Thus there is an injection
$$
 (\prod_{j\ge0}\mathbb Z_p)/c_0(\mathbb Z_p)
 \ \hookrightarrow\ \{\text{free-line connections trivial at every precision}\}/\text{isomorphism}.
$$
In particular the constant sequence one is an integrally nonsplit example, with no chosen mod-p frame required. Tensor product on these lines corresponds to addition of sequences. This identifies a nontrivial part of the rank-one limit obstruction, not all of it.

## Archive prompts

- [Leech pin restoration](https://github.com/eliottcassidy2000/math/commit/9b3fb9ebefe88aba9dfdd61a2184d65e1130f3ea) suggested tracking the actual frame mismatch, not just verifying a frame exists at each depth.
- [Harmonic Moore scaffold and repair barrier](https://github.com/eliottcassidy2000/math/commit/2e7ed5218596a72b7bfeb9af11fe60abd2b22aca) suggested updating one marked sheet at a time while preserving the lower-depth result.
- [The signed mod-nine carry](https://github.com/eliottcassidy2000/math/commit/665590c140a8bda62b0353a6e4513e1d4c9441) suggested separating the visible unit factor and the correction that can carry a negative-coordinate obstruction.
