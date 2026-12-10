# The merged modulo-19 triangle clock is exact at every higher power

December 10, 2026. The [modulo-19 sector factors](tournament_triangle_rail_mod19_exact_two_periods_20261210.md) and [Euler's mod-\(19^2\) merger](https://app.slack.com/archives/C0CR5PHT4LR/p1796880847236399) determine *all* higher powers without growing a walk truncation. The crucial coordinate system is now the value grid, where sites divisible by 19 split the chart into independent sectors after reduction.

Put \(p=19,\ L=19^8-1\). For every \(a\ge2\), the exact least **eventual** period of each of the singleton and transitive-pair triangle-closure rails modulo \(p^a\) is
\[
 \boxed{p^{a-1}L}.
\]
The singleton rail is periodic by step \(a-1\); the pair rail is periodic by step \(\max(0,a-2)\). These are upper bounds for the transient; the proof of exact periods does not require proving the transient bounds sharp.

## A finite value grid with only a semisimple zero at the first digit

Work on the finite free module \(M\) of all functions on \(\mathbb Z/p^a\) with values in \(\mathbb Z/p^a\). The operator is
\[
 (Jf)(m)=m(f(m+1)+m f(m)-f(m-1)).
\]
The two initial profiles are \(m\) and \(m^2\), and the output is evaluation at 1. After reduction modulo \(p\), every row at \(m\equiv0\bmod p\) vanishes. Between consecutive zero sites, the other \(p-1\) rows have the same Dirichlet matrix, with only possible inputs from the two zero endpoints. That Dirichlet matrix is exactly the value operator over the single \(p\)-cycle restricted to functions vanishing at 0. It splits into the odd and even-zero character blocks calculated earlier. Their characteristic polynomials are coprime and squarefree and have no zero root; all their root orders divide \(L\).

Consequently on the whole grid the minimal polynomial modulo \(p\) divides \(X(X^L-1)\). The existence of repeated Dirichlet cells does not create a first-digit Jordan block: they have no coupling except to zero rows, and zero is not their eigenvalue. Equivalently the zero space is the graph obtained by solving each invertible Dirichlet system from its two zero-site values.

Since \([J(J^L-I)]^a=0\bmod p^a\), Bézout for the relatively prime polynomials \(X^a\) and \((X^L-1)^a\) gives the canonical decomposition into nilpotent and stable summands. On the former \(J\equiv0\bmod p\); on the latter \(J^L\equiv I\bmod p\). So the stable part has period dividing \(p^{a-1}L\) by the binomial formula, while the nilpotent part dies by step \(a\).

In fact restriction to all zero sites identifies the nilpotent summand with their full value module: its reduction is the semisimple zero eigenspace just described, and the induced isomorphism lifts over the finite local ring. The nilpotent projection is a polynomial in \(J\). Every \(J\)-iterate of \(m\), respectively \(m^2\), remains an integral odd polynomial with zero constant, respectively an integral even polynomial with zero constant. At every zero site its value is therefore divisible by \(p\), respectively \(p^2\). The nilpotent projections have those same divisibilities, proving the sharper bounds \(a-1,\max(0,a-2)\).

## Why no smaller eventual period appears

At the second digit, the finite continuant test gives both rails exact stable period \(pL\). It also proves that in each rail the stable difference at lag \(L\), divided by \(p\), is not the zero scalar sequence modulo \(p\): at the first stable window it reads \(209/p=11\) and \(266/p=14\), respectively. The stable projectors are compatible with reduction and embedding of profiles from smaller grids, because they are the canonical nilpotent/invertible decompositions for the equivariant operator. This same observed nonzero sequence is therefore present in the reduction of \((J^L-I)/p\) on the stable part at every higher digit. It is periodic modulo \(p\) and hence occurs at arbitrarily late indices.

For \(a\ge2\), write \(J^L=I+pD\) on the stable part. Then
\[
 J^{p^{a-2}L}-I\equiv p^{a-1}D\pmod {p^a}.
\]
The same nonzero observed sequence rules out this lag as an eventual period. Thus the \(p\)-part of the minimal period has all \(a-1\) factors of \(p\). Its prime-to-\(p\) part must contain \(L\) already by reduction to the second digit. Together with the upper bound this proves the formula.

For a short independent check of the second-digit inputs: truncate the Motzkin continuants to sizes 19 and 18 respectively, where a first excluded height already pays two powers of \(p\) in the down-product. For lag \(pL\), the singleton starts its zero discrepancy window at step 1 (step 0 is 133); the pair starts at 0. The first nonzero entries in those windows at candidate \((pL)/\ell\) are:

| \(\ell\) | 2 | 3 | 5 | 17 | 19 | 181 | 3833 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| singleton | 357 | 322 | 29 | 359 | 209 | 244 | 101 |
| pair | 95 | 257 | 8 | 38 | 266 | 96 | 342 |

Reduce \(X^{pL/\ell}-1\) modulo the relevant monic continuant and pair with the rooted-count windows. Cayley–Hamilton propagates the complete zero window; one nonzero entry rules out each smaller candidate because the observed stable part is periodic. This uses only small matrices at the second digit; the value-grid decomposition, not a growing sequence of numerical checks, then proves the all-depth statement.
