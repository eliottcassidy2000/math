# Exact many-clock equality in wild characteristic

This extends [the tame peak criterion](https://github.com/eliottcassidy2000/math/commit/f2ce022c8a25918b5181c8a6b1fdd6533dc41aef) and [Euler's many-clock construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796915435982199). Work over \(\mathbb F_Q\) of characteristic \(p\), with distinct prime missing indices different from \(p\), a coprime observed character, and all original clocks nonsplit. Let \(g>1\) be the leading order, and suppose the trailing orders \(f_1,\ldots,f_d>1\) all divide \(g\). Put \(H=p2^{d-1}\), \(R=\operatorname{lcm}(f_1,\ldots,f_d)\). A positive primary peak means the maximum of a prime's valuations in the trailing orders is positive.

**Exact stable-coset criterion in every characteristic.** The long-level lower bound \(gH\) is attained in a stable coset if and only if at least one of the following holds:
1. \(p\mid g/R\).
2. Some prime has a unique trailing clock at its positive primary peak.
3. At the positive dyadic peak an odd number of clocks tie (\(p\ne2\)), or a positive dyadic peak exists (\(p=2\)).

In particular, in characteristic two **every even leading order in this regime attains the bound**. More generally, if \(g\) is a prime power the criterion is exact globally, including moving cosets. This says nothing about the exact next value when the bound is not attained.

## A quotient group algebra replaces the singular Fourier averaging

At equality the long axis uses a single orbit of \(g\) levels and each trailing slice is a minimal alternating cube (the line-sum argument in the tame note does not require a semisimple time action). Its signed array is a tensor product of trailing two-point differences. The long line sums vanish precisely when the sum of its \(g\) translates is zero.

We can test two-point differences within a nonfixed orbit, and with shifts of exactly prime order. For a difference across two separate orbits, first project onto one of the nonfixed orbit components, then apply \(1-T_i^{t_i}\) for a selected shift on that factor. If a same-orbit difference uses shift \(t\), choose a prime dividing its order and replace \(t\) by a multiple having that prime order; the new difference is obtained by applying a geometric-sum polynomial in \(T_i\) to the old one. Neither operation can make a vanishing norm nonzero, since they commute with time translation; the new cube remains nonzero. Conversely all these prime-order shifts are available. On a trailing relative identity axis in the moving-coset argument below, two fixed levels are simply an inert factor.

For the remaining active factors, write \(A=\prod_i C_{f_i}\) for their phase group, and \(\Delta\subset A\) for the diagonal time subgroup of order \(R\). Summing over one orbit of time sends each basis phase to the sum over its coset of \(\Delta\); these coset sums have disjoint supports even in characteristic \(p\). Thus after the obvious factor \(g/R\), the norm of the product vanishes exactly when
\[
\prod_i (1-[v_i])=0 \quad\hbox{in } \mathbb F_p[A/\Delta],
\]
where \(v_i\) is the class of the chosen prime-order step in axis \(i\). If \(p\mid g/R\) there is nothing more to show. Otherwise decompose \(A/\Delta\) into its primary groups: a factor with chosen prime \(\ell\) belongs to that group's algebra. The product vanishes exactly when one of its primary products vanishes, by the tensor product over a field.

## Primary obstruction

For \(\ell\ne p\), evaluate characters over an algebraic closure. A character of the \(\ell\)-primary quotient must sum to zero on the diagonal, and remains nonzero on the product only if it is nontrivial on each selected step. This is exactly the prime-local congruence in the tame note: the highest-depth axes dominate mod \(\ell\). A zero-sum character choice is impossible only when all highest-depth axes are selected for this prime and they consist of just one axis (odd \(\ell\)), or an odd number of axes (\(\ell=2\)). Each such selection is available.

For the \(p\)-primary factor, image steps of order \(p\) generate an elementary abelian subgroup. Before quotienting they are independent. The only possible relation introduced by the diagonal is the sum of the steps on **all** axes of largest positive \(p\)-depth. Indeed, a diagonal shift that lies in the span of order-\(p\) axis steps has to be a multiple of \(p^{a-1}\), where \(a\) is that largest depth; on shallower axes it is zero. Consequently the selected steps are independent unless every deepest axis is selected. Independence gives a nonzero product of distinct augmentation variables. If just one deepest axis is selected and is the entire top set, its image is zero and the product vanishes. For a tied top set of size \(t\ge2\) with all selected, choose \(t-1\) independent steps and write \(X_i=1-[v_i]\). The group algebra of their span is the truncated algebra with \(X_i^p=0\); the remaining step is the negative sum of the independent ones. The top product is
\[
\left(\prod_{i=1}^{t-1}X_i\right)
\left(1-\prod_{i=1}^{t-1}(1-X_i)^{-1}\right).
\]
In characteristic two it is zero, since every nonconstant term of the second factor repeats a variable of the first. For odd \(p\), the leading terms are distinct nonzero monomials with one variable squared, so the product is nonzero. Additional independent shallower steps tensor on nonzero factors. This is the wild replacement for the tame evaluation at roots of unity.

A nonzero balanced array made by the vanishing norm really has a visible ghost for some phases: it cannot vanish identically on the separable product of the root-of-unity grids, and all phase choices with an identity coordinate give zero by the line sums.

## Moving cosets when \(g\) is a prime power

At equality a contributing orbit of \(b\) cosets must satisfy \(b\mid g\) and \(b<g\), and use one orbit of \(g'=g/b\) long levels on return. Any trailing axis that splits on return can only translate. As in the tame proof, its axis prime is odd and different from the prime underlying \(g\), so a nonzero translation cannot stabilize its two levels after \(g'\) iterations. Thus such axes are inert. In the remaining axes, all depths subtract the same valuation of \(b\); the identity and multiplicity of the highest axes are unchanged unless all split. A strict gap between longest and maximum trailing depth stays strict, and if all split in the wild case this gap was present originally. The indicated primary tests are therefore invariant for possible equality witnesses on return. A stable coset attains every allowed case, proving the global assertion.

Example: over \(\mathbb F_{128}\), each of the missing primes \(5,29,113\) has order four for the field Frobenius, since \(128^2+1=5\cdot29\cdot113\). The two trailing clocks tie, but this is a **wild** dyadic tie and the exact global root budget is \(4\cdot2\cdot2=16\), not the \(3/2\)-larger budget from the tame three-equal-clock case.
