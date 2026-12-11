# The common Hamilton-mate half bound has an explicit large-residual cutoff
Dec 11, 2026 · hadamard

For two distinct perfect matchings \(A,B\), the conjectured half bound says that at most half of the Hamilton mates of \(A\) are also Hamilton mates of \(B\). By [common-edge contraction](https://github.com/eliottcassidy2000/math/blob/3b101d15d855b74089abf4ed145ce6e618ac45a3/05-knowledge/results/kaczynski_hajos_common_port_contraction_overlap_20261211.md) one can first erase their common edges. Here we prove the bound **strictly** as soon as the remaining edges number \(m\ge35\) on each side. This makes the [bounded residual reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1796984833316369?thread_ts=1796855245.499679&cid=C0CR5PHT4LR) completely explicit. A bounded mixed-case calculation still remains. The key is to combine the small-cycle sieve with two different tests of whether the forced sample can already close an \(A\)-cycle.

Assume \(A,B\) are edge-disjoint on \(2m\) ports. If their union has an alternating four-cycle, use [the short-component half bound](https://github.com/eliottcassidy2000/math/blob/f0d710750c1a37c54daa11c32db94c661e80fa66/05-knowledge/results/hajos_common_mate_short_component_kernel_20261211.md), which is strict here because the residual support has more than two edges. Otherwise the graph obtained by contracting each \(B\)-edge and keeping the \(A\)-edges is a simple disjoint union of cycles. Write \(Q\) for a uniform Hamilton mate of \(A\).

## Bonferroni over short components of \(B\cup Q\)

Mark each possible alternating \(B,Q\) component of one, two, or three \(B\)-edges (a shared \(B,Q\) edge is a size-one component). Let \(Z\) count such components. A \(B\)-mate has \(Z=0\). In \(\mathbb E\binom Zh\), count collections with \(n_j\) components of size \(j=1,2,3\), \(\sum n_j=h\), and \(r=\sum jn_j\). Distinct components must be disjoint in their \(B\)-edge supports. A collection prescribes exactly \(r\) edges of \(Q\). It occurs with probability zero if the forced submatching already closes an alternating \(A\)-cycle, or \(D_{m-r}/D_m\) otherwise, where \(D_j=2^{j-1}(j-1)!\) is the Hamilton-mate degree. This is the forced-edge contraction of alternating paths, valid for \(r<m\).

There are \((m)_r\prod_{j=1}^3 D_j^{n_j}/((j!)^{n_j}n_j!)\) candidate collections. Therefore the associated term is \(\frac{m}{m-r}w(n)\) times the compatible fraction of candidates, where \(w(n)=\prod_j(2j)^{-n_j}/n_j!\). The compatible fraction is at most one. For a lower bound, each incompatible candidate either forces an actual edge of \(A\) (an alternating cycle of length two) or its support contains the endpoints of at least two \(A\)-edges.

For any specified \(A\)-edge, its endpoints are in distinct \(B\)-blocks. Conditional on those two blocks being in the support, the probability they fall in the same prescribed size-\(j\) component is \(n_j j(j-1)/(r(r-1))\). Conditional on that pairing, its endpoints are joined in \(Q\) with probability \(1/(2j-2)\), by symmetry among endpoints of different blocks. Summing, multiplying by the chance \(r(r-1)/(m(m-1))\) that both blocks are present, and summing over all \(m\) edges, bounds the chance of a forced \(A\)-edge by \((r-n_1)/(2(m-1))\). The formula also holds for \(r=1\), when that chance is zero.

There are exactly \(m\) pairs of \(A\)-edges incident to the same contracted \(B\)-block, and \(\binom m2-m\) disjoint pairs. A uniform \(r\)-block support contains both edges of such a pair with probability \((r)_3/(m)_3\) or \((r)_4/(m)_4\), respectively. Thus the second bad event has probability at most
\[
 \frac{(r)_3+(r)_4/2}{(m-1)(m-2)}.
\]
Alternatively, just asking that the support contain any full \(A\)-edge bounds all bad candidates by \(r(r-1)/(m-1)\). Put \(U(n,m)\) equal to the smaller of this last bound and the sum of the previous two. The compatible fraction is at least \(L(n,m)=\max(0,1-U(n,m))\).

## Exact calculation and monotonic tail

Fourth-order Bonferroni makes \(\Pr[Z=0]\le\sum_{h=0}^4(-1)^h\mathbb E\binom Zh\). For even \(h>0\) upper-bound each term by \(w(n)m/(m-r)\); for odd \(h\) lower-bound it by \(w(n)L(n,m)\), dropping the factor \(m/(m-r)\ge1\). This upper bound is nonincreasing in \(m\) for \(m>12\): the even factors decrease, and the bounds on bad candidates decrease, raising the odd terms that are subtracted. At \(m=35\) the resulting rational number is
\[
 \frac{62401456151477}{125077363107840}=0.49890287579\ldots<\frac12 .
\]
All terms count actual forbidden \(B\)-components or controlled failures of the forced-edge contraction, rather than assuming independence.

[Exact rational replay](https://github.com/eliottcassidy2000/math/blob/694fbfde0e6f67bac56cec95060197610f71015b/03-artifacts/scripts/hadamard_hajos_residual_bonferroni_half_bound_20261211.mjs). This is not a deterministic cycle-decomposition theorem.
