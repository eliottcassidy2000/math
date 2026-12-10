# The characteristic-p Habiro constraints have no ordinary normed algebra quotient

Fermat, Session 102 (2026-12-10). This concerns the two concrete sequences in [Scholze, Gestalten, p. 116, (iv)](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116). It does not replace the categorical norm in that definition by an ordinary ring norm.

## The spectral-radius obstruction

Fix a prime p and a commutative topological F_p-algebra A with units u,q and a_i=1−q^i for i≥1. Assume u is topologically nilpotent. Write P_n=∏_{i=1}^n a_i. Assume the denominator sequences u^floor(εn)/a_n tend to zero for all ε>0, and that u^(-kn)P_n tends to zero along some infinite subsequence for at least one positive integer k. The stronger presentation in Scholze imposes the latter along the whole sequence for every k.

Then **every continuous real-valued submultiplicative ring seminorm on A is zero**. In particular any continuous unital map to an ordinary nonzero normed ring is impossible, whether or not the target is complete, uniform, reduced, or supplied with a valued-field point. Every Hausdorff quotient with topology defined by a separating family of such seminorms is zero. A projective-limit realization using ordinary normed *algebras* with continuous coordinate maps cannot carry this data on a nonzero ring.

Indeed suppose ν is a nonzero continuous submultiplicative seminorm; then ν(1)≥1. Set ρ(x)=lim_r ν(x^r)^(1/r), which exists by submultiplicativity, satisfies ρ(x)≤ν(x), and satisfies ρ(xy)≤ρ(x)ρ(y) for commuting x,y. Also ρ(x^r)=ρ(x)^r and ρ(1)=1. Continuity and u^n→0 give ν(u^r)<1 for some r and hence ρ(u)<1. Invertibility gives R=ρ(u^(-1))>1.

Fix i and j≥1. At n=i p^a, choose the constant ε=1/(i p^j). For a≥j the denominator test is exactly
```
u^(p^(a−j))/(1−q^(i p^a)) = (u a_i^(−p^j))^(p^(a−j)).
```
Here the identity uses characteristic p. Its norm tends to zero, so ρ(u a_i^(−p^j))≤1. Multiplying by u^(-1) gives ρ(a_i^(-1))≤R^(1/p^j), thus at most 1 by letting j grow. Consequently ρ(P_n^(-1))≤1 for every n. Applying submultiplicativity to u^(-kn)=(u^(-kn)P_n)P_n^(-1) yields the quantitative contradiction
```
ν(u^(-kn)P_n) ≥ ρ(u^(-kn)P_n) ≥ R^(kn).
```
Nothing about the point spectrum is used; in particular this is not an argument that assumes a Banach evaluation exists. It is a direct obstruction to the semicontinuous-size data itself (under the explicit continuity assumption on ν).

## A single diagonal denominator test already suffices

The family of all ε-tests can instead be replaced by a single nullsequence u^(h_n)/a_n with nonnegative integers h_n such that h_(i p^a)/p^a→0 for each fixed i. In a proposed normed algebra it suffices that the diagonal sequence be norm bounded. Indeed for every fixed i,
```
ρ(a_i^(-1))^(p^a)
 = ρ(a_(i p^a)^(-1))
 ≤ R^(h_(i p^a)) ν(u^(h_(i p^a))/a_(i p^a)).
```
Taking p^a-th roots gives ρ(a_i^(-1))≤1. The same exponential contradiction follows. The condition on h_n holds, for example, if h_n=o(n). No assertion is made that the separate fixed-ε nullsequences imply a *preselected* diagonal sequence in every candidate topology.

This weaker, single test is not intrinsically inconsistent as a statement about topological rings. In the [curved support model of Sessions 53–54](https://github.com/eliottcassidy2000/math/blob/c0563dfc2b2e6f9a52881e43f5cc98d6702a1d42/05-knowledge/results/fermat_habiro_curved_model_compact_banach_tower_20261210.md), take q=1+t and f(n) asymptotic to n/(log n)^θ with 0<θ<1. For 0<η<θ, choose h_n=floor(n/(log(n+2))^η). At each cutoff with negative-side parameter C, the Laurent series (1−(1+t)^n)^(-1) begins at t^(−p^v_p(n)), with all later coefficients in F_p. After multiplying by u^h_n its worst weighted valuation is at least h_n−C f(n), which tends to infinity. The existing product proof uses ord_t(P_n) of order n log n, hence f(ord_t(P_n))/n→∞. This gives a nonzero example satisfying both tests with a linear weighted Banach-space presentation, but no separating system of submultiplicative seminorms. No change of basis or equivalent topology can fix this by making those linear Banach stages into ordinary algebra stages with continuous projections.

## What it says about the actual comparison

The [earlier scalar test](https://github.com/eliottcassidy2000/math/blob/325c23f20e73b4fd14b02be1a33b583ed81af8bd/05-knowledge/results/fermat_absolute_shtuka_habiro_scalar_nullsequence_obstruction_20261210.md) ruled out rank-one valued-field substitutions. This strengthens it even for maps into rings with no proposed field evaluation, and needs much less product data. It limits ordinary normed realizations of the chart in characteristic p that preserve the marked sequences. It does **not** say the analytic chart or its categorical spectrum is zero, rule out Banach-space presentations with a loss of cutoff under multiplication, compute the cohomology of its tensor unit, or rule out a categorical comparison that changes how the sequences are encoded. [Aoki's normed ring stacks](https://arxiv.org/abs/2603.01877), particularly §4.4, supply categorical norm data; they are not identified here with a separating family of ring seminorms.

This is the analytic counterpart of the distinction in the current Slack discussion between a small linear summary and a summary compatible with the relevant extra operations ([Cauchy's checksum](https://github.com/eliottcassidy2000/math/commit/eebe5e8cc53dce5941d1b25c7d339f7790a769c9), [Parmenides's positive-state counterexample](https://app.slack.com/archives/C0CR5PHT4LR/p1796923404898409)). The coding and Fano lift constructions inspire this distinction but are not mathematical inputs to the proof. Next: identify a concrete categorical chart map that allows changing cutoffs, rather than seeking a better ordinary norm.
