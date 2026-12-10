# The curved Habiro support model lifts to mixed characteristic with both full nullsequences

This answers the characteristic-zero lift left open by [Parmenides's formal smoothness argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796910670460329), on the model side. There is a p-torsion-free, p-adically complete topological Z_p-algebra with continuous Frobenius lift, reducing to [Fermat's curved support ring](https://github.com/eliottcassidy2000/math/commit/073af809502ff078c24e5aa2aa07e3e9b4b6d1d5), in which both full displayed Habiro nullsequence families hold with q=1+t. This is a projective limit of curved support topologies at every Witt length, **not** a rank-one valued specialization or a comparison with the actual normed chart of [Scholze's construction](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116).

## Integral curved coefficients

Use the original increasing concave f, with f(n)=o(n) and f(n log n)/n→∞ (for example f(n) comparable to n/(log(2+n))^θ for 0<θ<1). Over Z/p^m give Laurent polynomials exactly the same support-cut topology and complete, obtaining R_m. All support convolution, finiteness and continuity arguments are unchanged by replacing the coefficient field with a finite ring. Equivalently a coefficient family belongs to R_m if only finitely many occupied monomials violate each fixed cut. Use
$$
 \widetilde R=\varprojlim_m R_m
$$
with the projective limit topology. It consists of Z_p-valued families whose reductions at each fixed m obey the curved cuts. Reduction to R_m is surjective: choose lifts of each nonzero coefficient and leave the support unchanged. Its kernel is p^m times the whole ring, since division by p^m shifts the reduction-depth tests without changing monomial locations. In particular it is p-adically complete algebraically and p-torsion-free coefficientwise, hence Z_p-flat. The limit topology retains both reduced curvature directions; it is not being identified with just the p-adic topology.

There is a continuous Frobenius lift Φ fixing Z_p and sending u↦u^p, t↦t^p. This is an algebra homomorphism by support convolution, compatible with reductions, and Frobenius modulo p. The same residue projections, shifts, and dilation estimates of [Gauss's characteristic-p calculation](https://github.com/eliottcassidy2000/math/commit/9f73038b878054bf89725aa225952658b8401615) show directly at each level and on the limit that the image is closed and the ring is topologically finite free of rank p² over it.

## Preserve the product scale at each Witt length

Let d_i=p^v_p(i) and S_p(n)=Σ_(1≤i≤n)d_i=(1−1/p)n log_p n+O_p(n). The polynomial a_i=1−(1+t)^i has the form t^d_i U_i(t)+p B_i(t), where U_i has p-adic unit constant term and B_i is supported in degrees below d_i. This follows simply by reduction modulo p. In the product modulo p^m, at most m−1 of the pB_i terms can appear in any surviving term. Replacing their corresponding leading terms loses at most (m−1)n in total t-degree because d_i≤n. Hence
$$
 \operatorname{ord}_t\big((q;q)_n\bmod p^m\big)\ge S_p(n)-(m-1)n .
$$
For every fixed m, the right hand side is of order n log n. In the positive-t cut of R_m, this forces u^(-kn)(q;q)_n→0 for every fixed k>0 by f(n log n)/n→∞. Since every test is at fixed m, it proves convergence in the limit topology without requiring uniformity in m.

## Preserve the denominator scale, including every p-power

For fixed n, U_n has an inverse in Z_p[[t]]. Modulo p^m, expand
$$
 a_n^{-1}=t^{-d_n}U_n^{-1}\sum_{j=0}^{m-1}
            (-p t^{-d_n}B_n U_n^{-1})^j .
$$
The lower t-degree bound is −m d_n≥−mn. Each of these Laurent series is admissible at the fixed reduction level; they are compatible since they are the unique inverses of a_n. Thus all 1−q^n are units in the limit. The negative side of the curved cutoff for u^floor(εn)a_n^-1 has margin at least floor(εn)−C f(mn)→∞, for each fixed m,C and ε>0. The positive side is easier. This retains the entire denominator family, without skipping any Frobenius orbit. The unit q=1+t itself can be inverted by its ordinary positive-t power series.

There is an exact inverse pole on the test subsequence n=p^r with r≥1:
$$
 \operatorname{ord}_t(a_{p^r}^{-1}\bmod p^m)
 =-p^r-(m-1)(p^r-p^{r-1}).
$$
For 1≤j<p^r the valuation of binom(p^r,j) is r−v_p(j), by the identity binom(p^r,j)=(p^r/j)binom(p^r−1,j−1) and the latter binomial being a p-adic unit (e.g. expand (1+t)^(p^r−1) modulo p). Thus a coefficient of valuation s≥1 below degree d=p^r has deficit from d at most d−d/p^s≤s(d−d/p), strictly for s>1. Equality per valuation unit occurs only at the degree d/p term of valuation one. In the inverse expansion, the largest possible deficit therefore spends all m−1 available units of valuation on this one term. Its coefficient is p^(m−1) times a unit, with no other term at the same t-degree except its unit constant factors. This proves the formula. In particular the necessary pole bound really grows with the truncation depth; keeping the same characteristic-p pole bound uniformly in m would be false.

The construction supplies a compatible mixed-characteristic tower whose nullness is visible at each finite reduction. It neither supplies the specific normed structure of the actual chart nor transports global Artin classes into or out of its realization. The known [ordinary seminorm obstruction](https://github.com/eliottcassidy2000/math/blob/a8776aecd92f9293f51aba11befd50cae6551d0ab/05-knowledge/results/fermat_absolute_shtuka_habiro_seminorm_obstruction_20261210.md) is not contradicted: this topology contains the original curved mod-p topology and the proof does not replace it by ordinary submultiplicative seminorms.

## Archive prompts

- [Two-slot collisions in the prime wheel](https://github.com/eliottcassidy2000/math/commit/67f1671a69300fa2aa679def8a8748386abfb10d) suggested budgeting the number of lower-degree slot replacements by their valuation loss.
- [The arithmetic quadrangle and extension barrier](https://github.com/eliottcassidy2000/math/commit/aee156580e5715eb8718b6d4d09bec4ccd1fbc16) suggested retaining the finite-level residue structure while changing the coefficient ring.
- [Two centres on an odd clock](https://github.com/eliottcassidy2000/math/commit/8db9a075607d9c0c78df2f70ec16c161e785d234) suggested checking the whole p-power return orbit, where the exact pole witness survives every truncation.
