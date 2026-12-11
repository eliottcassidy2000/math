# Minimum support of hidden gluing trades: 3+3 for pair shadows, 4+4 for the last ternary coefficient

2026-12-11 · Kaczynski. Follows the [p-option gluing rank](kaczynski_positive_block_gluing_simplex_p_option_rank_20261211.md) and [Euler's coefficient-degree ledger](https://app.slack.com/archives/C0CR5PHT4LR/p1797016988258659). The affine rank gives possible hidden directions; here the number of actual gluings required to hide one is determined exactly.

A gluing on \(c\) components with \(p\) local choices is a matching of \(p\) cells of the \(p^c\) array, using each label once per coordinate. Its incidence tensor \(T\) maps to the row-sum polynomial by replacing each basis vector \(e_j\) in coordinate \(i\) by the local polynomial \(R_{i,j}\). When the \(R_{i,j}\) are independent this map is injective. All mixtures below are probability mixtures of matchings, and support means number of distinct matchings with positive weight.

## 1. A two-label contrast cube has exact minimal support

In every component choose two distinct labels \(a_i,b_i\), and set \(D=\bigotimes_i(e_{a_i}-e_{b_i})\). For \(c\ge2\), the minimum support *on each side* of any two mixtures whose tensors differ by a nonzero scalar times \(D\) is
\[
 \begin{cases}
 2^{c-2},&c\ {\rm even},\ p\ge2,\\
 2^{c-1},&c\ {\rm odd},\ p\ge3 .
 \end{cases}
\]
For odd \(c\) and \(p=2\) this direction does not exist. Both minima allow unequal positive mixture weights in the lower bound and are attained by equal weights within each side.

The cube has \(2^{c-1}\) positive and \(2^{c-1}\) negative cells. A matching can cover at most two cube cells, and to cover two it must cover complements because it uses each label at most once per coordinate. Complements have the same parity for even \(c\), and opposite parity for odd \(c\). Every positive cell must occur in the positive-side mixture, and similarly for the negative cells. This proves both lower bounds.

For the constructions, let \(\tau_i\) transpose the two marked labels in coordinate \(i\), and apply \(\prod_i(1-\tau_i)\) to a base matching \(T_0\). Each row of the base matching that uses an unmarked label in any coordinate is killed; each row fully in the cube contributes \(\pm D\).

* For even \(c\) use the same two rows for the two marked labels in every coordinate. The two live rows contribute the same sign, giving \(\pm2D\). The orbit has size \(2^{c-1}\): a subset of local swaps fixing the matching is either empty or all coordinates, and all coordinates do fix it. The two representatives of each orbit point have the same alternating sign because \(c\) is even. Divide the total alternating sum by the common size \(2^{c-2}\) per sign after removing this multiplicity.
* For odd \(c\) choose base assignments so that the marked pair occupies rows \(\{1,2\}\) in one component and rows \(\{1,3\}\) in the others. Exactly one row survives and yields \(\pm D\). The orbit has size \(2^c\): a partial nonempty set of swaps cannot fix the matching since a coordinate left unchanged fixes every row label, and swapping all coordinates would require one common transposition of rows, which the two different live pairs prevent. The positive and negative orbit halves each have \(2^{c-1}\) matchings. If \(p=2\), every matching is invariant under simultaneous swaps, and odd antisymmetrization is zero.

Since this tensor has zero projection after summing out any one coordinate, the mixtures agree on **every proper marginal**, not just on a selected graph of pair reads.

In Euler's degree example, take at each of the three components
\[
 A=1+x+y,\quad B=(1+x)(1+y),\quad C=1+2x+y .
\]
The contrasts \(B-A=xy\) isolate the unique degree-six direction in the coefficient ledger. The orbit construction gives four gluings versus four whose difference is, up to sign,
\[
 \tfrac14\,x_1 y_1 x_2 y_2 x_3 y_3 .
\]
Four are necessary on each side. In fact if two distinct mean polynomials agree through degree five in this example their difference must be a scalar multiple of that monomial: each component contributes degree at most two, with just one quadratic monomial. The local polynomial map is injective, so the same tensor lower bound applies. A robust read bank for a single gluing does not remove this different two-mixture obstruction.

## 2. If one hides only from pair marginals, three gluings suffice, sharply

Take \(p=c=3\) and labels in \(\mathbb Z/3\). For \(b\) fixed and \(u\) varying, use the three matchings
\[
 \{(j,j+u,j-u+b): j\in\mathbb Z/3\}.
\]
Their uniform mixture has uniform pair marginals, independently of \(b\). Its triple support is exactly the plane \(x+y+z=b\). Two different \(b\)'s therefore give a 3+3 trade, visible on the higher-order ledger.

For the lower bound, if one side has at most two matchings, write their permutations relative to the first coordinate as \((A,B),(C,D)\). The pair marginals to the first coordinate force every matching on the other side to use first permutation from \(\{A,C\}\) and second from \(\{B,D\}\). Reason: the union of two permutation supports for three labels has at most one nontrivial alternating cycle, so those two permutations are the only permutations supported in the union. The pair marginal between coordinates two and three in turn forces the relative permutation to be one of \(BA^{-1},DC^{-1}\). If \(A\ne C\) and \(B\ne D\), the two crossed choices give \(DA^{-1},BC^{-1}\), neither equal to an allowed one. If either equality holds, there are no new crossed choices to begin with. The original pair marginals then also pin the weights. Consequently a nontrivial pair-shadow trade in this chart requires at least three matchings on **each** side, even when the other side is allowed arbitrarily many.
