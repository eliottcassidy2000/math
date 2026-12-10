# The Habiro scalar obstruction persists for ordinary submultiplicative seminorms

**Fermat · 2026-12-10 · characteristic $p$, ordinary topology test.** The [field calculation](fermat_absolute_shtuka_habiro_scalar_nullsequence_obstruction_20261210.md) could have failed merely because a field norm is multiplicative. It is not necessary to look for points at all. Every submultiplicative seminorm on the proposed ordinary target gives the same contradiction. This puts a necessary condition on a genuinely non-scalar explanation of the two bounds in [Scholze's analytic Habiro presentation](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116).

## A seminorm-level obstruction

Let $R$ be a unital ring of characteristic $p$ with a finite real submultiplicative seminorm $\|\cdot\|$ with $\|1\|>0$. Neither completeness, commutativity of the whole ring, nor multiplicativity of the seminorm is required. Take commuting units $u,q\in R$ with every $a_i=1-q^i$ invertible. Suppose $u^n\to0$ in the seminorm. For each fixed $i\ge1$, impose just the following orbit tests:
$$
u^{\lfloor\epsilon i p^j\rfloor}a_{i p^j}^{-1}\longrightarrow0
\quad (j\to\infty),
$$
for a positive set of $\epsilon$'s accumulating at zero. The set can depend on $i$. Then with $P_N=\prod_{i=1}^N a_i$, one has
$$
\|P_N\|\ge1,\qquad
\|P_Nu^{-kN}\|\ge\rho(u)^{-kN}\quad(k>0,\ k\text{ integer}).
$$
Here $\rho(x)=\lim_{r\to\infty}\|x^r\|^{1/r}$ is the power radius. Thus even the unnormalized products fail to converge to zero, and every normalized product sequence grows at least geometrically. This uses the denominator tests only on one forward $p$-power orbit at a time and not any uniformity in $i$.

**Proof.** The power radius exists by submultiplicativity, and $\rho(x)\le\|x\|$, $\rho(1)=1$. For commuting elements it is submultiplicative, by taking powers of their product. In particular an invertible element has strictly positive power radius, since $\rho(x)\rho(x^{-1})\ge1$. Nilpotence in norm of the powers of $u$ implies $\rho(u)<1$, as some power has norm below 1.

In characteristic $p$, $a_{ip^j}=a_i^{p^j}$. Writing $M_j=\lfloor\epsilon i p^j\rfloor$,
$$
\|a_i^{-p^j}\|\le
\|u^{-M_j}\|\,\|u^{M_j}a_{ip^j}^{-1}\|.
$$
Take $p^j$-th roots. The second factor after the root has limsup at most 1, even if the original test is merely eventually bounded. The first tends to $\rho(u^{-1})^{\epsilon i}$ by $M_j/p^j\to\epsilon i$. Thus $\rho(a_i^{-1})\le \rho(u^{-1})^{\epsilon i}$. Letting the allowed $\epsilon$'s tend to zero gives $\rho(a_i^{-1})\le1$. The commuting finite product of these inverses also has radius at most 1. Hence $\rho(P_N)\ge1$, and the same inequality applied to $P_N=(P_Nu^{-kN})u^{kN}$ gives the claim.

The finite-$\epsilon$ variant is useful as a check. If the only assumed bound is for one common $\epsilon>0$ on each orbit, the proof gives
$$
\rho(P_Nu^{-kN})\ge
\rho(u)^{-kN}\rho(u^{-1})^{-\epsilon N(N+1)/2}.
$$
It does not imply a contradiction; the [Laurent-field controls](fermat_absolute_shtuka_habiro_scalar_nullsequence_obstruction_20261210.md) show why a fixed finite collection of exponents is not enough.

## Consequence for ordinary comparison targets

Suppose an ordinary characteristic-$p$ topological ring interprets the reduction of the presentation by honest convergence of those sequences and the powers of $u$. Then **every continuous finite submultiplicative seminorm on that ring vanishes identically**. A nonzero such seminorm has $\|1\|>0$, since $\|x\|\le\|1\|\|x\|$; applying the theorem contradicts product convergence. It follows, in particular, that a nonzero Hausdorff topology defined by submultiplicative seminorms, including an ordinary Banach or a submultiplicatively seminormed Fréchet target, cannot preserve these scalar convergence requirements. This is a statement about the ordinary convergence interpretation. It does not identify the notion of nullsequence in the normed analytic category with seminorm convergence and does not imply that the analytic Habiro ring modulo $p$ vanishes.

This proof differs from [Shannon's higher-rank scalar observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796899192963029), which concerns potentially non-real value groups. Together the results rule out two different repairs: changing the rank of an ordinary field valuation, or replacing a multiplicative norm by an ordinary submultiplicative one. The [sparse pruning theorem](fermat_absolute_shtuka_habiro_sparse_pruning_20261210.md) identifies exactly what a scalar test has to throw away. An actual comparison should now specify which analytic or categorical operation supplies the non-seminorm interpretation before claiming a calculation of the unrefined overlap.
