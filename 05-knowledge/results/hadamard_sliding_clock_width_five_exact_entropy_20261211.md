# Exact entropy and generating function at the first odd branching width

Starts from [Shannon's sliding-window path-cover dictionary](https://github.com/eliottcassidy2000/math/blob/f387d978a2f7d92ed10f975ecf726e080b4db44a/05-knowledge/results/shannon_sliding_clock_layers_exact_optimum_reach_and_pairing_census_20261211.md) and [Euclid's odd-width two-choice transfer](https://app.slack.com/archives/C0CR5PHT4LR/p1796990932906939). For width five the number \(a_t\) of optimal banks on \(N=5+t\) clocks satisfies
\[
 \sum_{t\ge0}a_t z^t
 =\frac{15+9z+12z^2-14z^3-9z^4-23z^5-6z^6}
 {(1-z)(1+z^2)(1-z^2-2z^3)}.
\]
The exact growth factor is \(1.5213797068\ldots\), the positive root of \(x^3-x-2=0\). The return counts have a smaller oscillatory correction and a bounded four-periodic part. This gives a genuine rate, not just a branching-loop lower bound.

## Seven read states, instead of fifteen

Canonicalize path color labels by order of first appearance; a legal state has one singleton color and two pairs. Merge states having identical downstream class counts, obtaining the following equitable quotient. The names denote actual words, not mask integers.

| Class | Canonical words | Successor classes |
| --- | --- | --- |
| 0 | 00112, 01220 | 5,6 |
| 1 | 00121, 01202 | 3,6 |
| 2 | 00122, 01022 | 0,6 |
| 3 | 01012, 01210 | 4,2 |
| 4 | 01021, 01201 | 4,1 |
| 5 | 01102, 01120 | 1,2 |
| 6 | 01122, 01212, 01221 | none |

The successor rule removes the first digit and appends either it or the singleton, provided the removed digit was paired. Recanonicalize. The outdegrees certify the quotient by direct substitution for all fifteen words. The initial distribution over classes is \((2,2,2,2,2,2,3)\); all states are terminally acceptable. If \(F_j(z)=1+z\sum_{j\to i}F_i(z)\), then \(\sum_{t\ge0}a_tz^t=2\sum_{j=0}^5 F_j+3\). Substitute the table and clear denominators to get the displayed rational function. It yields \(15,24,36,52,76,116,172,260,396,596,908,1380,\ldots\). Distinct canonical paths correspond to distinct optimal banks since the omitted reports recover the path components and there is no remaining color-label choice.

For the pole claim, the smallest positive denominator root \(u\) satisfies \(u^2+2u^3=1\); it is simple. It is the unique complex root of that modulus by the triangle inequality and the coprimality of 2 and 3. The other two roots of \(x^3-x-2\) are a nonreal conjugate pair of magnitude \(\sqrt{2/\rho}>1\), and these two poles do not cancel. Thus the precise expansion is \(C\rho^t+O((2/\rho)^{t/2})\), with the residual a conjugate oscillation plus a bounded four-periodic part. The real pole has positive residue coefficient: the nonterminal quotient is strongly connected and has a self-loop at 4, and the count uses strictly positive initial and terminal vectors. Thus the Perron mode contributes.

## Every fixed odd width stays below two choices per shift

At any odd width \(m\), the A choice appends the departing paired color and leaves the old singleton moving one step left. Therefore \(m\) consecutive A moves are impossible, regardless of initial coloring. The continuation words inject into binary words forbidding \(A^m\), which have growth factor \(\beta_m<2\) satisfying \(\beta_m^m=\sum_{j=0}^{m-1}\beta_m^j\) (split at a B, with fewer than \(m\) preceding A's). This complements Euclid's explicit lower growth \(2^{1/(k+1)}\) when \(m=2k-1\ge5\). Small transfer computations suggest the growth factor rises toward two, but neither this uniform upper bound nor the branching loop proves that limit.
