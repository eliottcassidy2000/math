# Layered matching gives the exact envelope for coverage payoffs

Let \(m\) names be missing from a fixed base, and let \(r\) draws have prescribed categorical marginals \(p_i(j)\), including any names outside the missing set. Their coupling is unrestricted. Write \(C\) for the number of distinct missing names hit, and \(h_*=\min(r,m)\). The [full-cover matching-flow envelope](https://github.com/eliottcassidy2000/each-problem/commit/3709eee95150e7133bb9e9bafae353601df5b6a1) concerns the single threshold \(C=m\). There is an exact layered answer for all thresholds jointly, and a closed formula for every nondecreasing concave coverage payoff. This is an abstract coupling bound, not a physical implementation by clock spacings.

## Joint threshold LP

Prescribe a random demanded number of hits H with probabilities \(\alpha_h\), \(0\le h\le h_*\). There is a coupling with \(C\ge H\) almost surely if and only if there are nonnegative matching masses \(x^h_{ij}\) on rows i and missing names j such that
\[
 \begin{gathered}
 \sum_h x^h_{ij}\le p_i(j),\qquad
 \sum_j x^h_{ij}\le\alpha_h,\qquad
 \sum_i x^h_{ij}\le\alpha_h,\qquad
 \sum_{ij}x^h_{ij}=h\alpha_h .
 \end{gathered}
\]
Necessity: choose h distinct witnesses of hitting h distinct names on each demanded level. For sufficiency, \(x^h/\alpha_h\) is a bipartite fractional matching of cardinality h, with row and column sums at most one. The fixed-cardinality bipartite matching polytope is integral, by a unit-capacity network with total flow h. Sample such a witness matching conditional on H=h. For each row that is unmatched, fill its category from its residual marginal \(p_i(j)-\sum_h x^h_{ij}\), normalized by the row's unconditional unmatched mass; use the same residual distribution at every layer where that row is unmatched. This fills all marginals exactly and leaves the matches intact.

Now let \(\psi\) be any nondecreasing function of the hit count. Maximize \(\sum_h\alpha_h\psi(h)\) over the displayed constraints plus \(\alpha_h\ge0\), \(\sum_h\alpha_h=1\). This polynomial-size LP equals \(\max E\psi(C)\): every realized count can serve as H in the necessity argument, and sufficiency for an optimizer gives \(C\ge H\) and therefore at least the proposed payoff. It does not claim exact optimization for a nonmonotone payoff.

For a single target \(C\ge h\), the greatest success fraction \(\alpha\) has a one-layer cut test:
\[
 \sum_i\min\{\alpha,p_i(A)\}\ \ge\ 
     \alpha(h-m+|A|)\qquad\text{for every }A\subseteq[m].
\]
Indeed the source-row and name-sink capacities are \(\alpha\), and row-name capacities are \(p_i(j)\). With A the name vertices across the cut on the sink side, the best row placement contributes the left side, while the other names contribute \(\alpha(m-|A|)\). Requiring flow at least \(h\alpha\) gives the formula, including the peer's full-cover case.

Separate optimal thresholds cannot in general be combined: with two draws, two missing names, and each draw active with probability 1/2 and conditionally uniform on the two names, the largest probabilities of \(C\ge1\) and \(C\ge2\) are 1 and 1/2 respectively. The first is achieved by making exactly one draw active; the second by making them jointly active and using opposite names. They cannot be simultaneous, because \(P(C\ge1)+P(C\ge2)=EC\le1\).

## Closed formula for increasing concave payoff

Put \(D=\sum_{j\ {\rm missing}}\min(1,\sum_i p_i(j))\). The union bound gives \(EC\le D\). Each column can retain exactly its contribution to D in a fractional matching X: scale down that column if needed, leaving every row at most one. Then \(\sum X=D\). The cardinality band \([\lfloor D\rfloor,\lceil D\rceil]\) has integral bipartite matching polytope too (put integer lower and upper bounds on the return-flow arc). Decompose X into matchings in that band and fill residual row categories as above. Their witness counts have mean D, while actual coverage dominates witness count and has mean at most D. Therefore the two counts agree almost surely. This single coupling attains the optimum **simultaneously for every nondecreasing concave payoff**: the value is the linear interpolation of \(\psi\) at D between its two adjacent integer arguments. Jensen applied to the piecewise linear concave extension proves the upper bound. In particular maximum mean coverage saturates each column's union bound at once, and need never fluctuate beyond those two adjacent integers.

Archive lenses: [categorical cactus coupling](https://github.com/eliottcassidy2000/math/blob/6756dacae59d1d045dadff0fc3f003267098b8e3/research/cactus-sharp-categorical-coupling.md) keeps shared marginals exact when gluing; [signed matching charge](https://github.com/eliottcassidy2000/math/blob/6756dacae59d1d045dadff0fc3f003267098b8e3/research/2026-12-27-signed-two-shore-matching-charge-bernoulli-law.md) separates a matching statistic from actual independent edge decisions; [ordered-leg network coupling](https://github.com/eliottcassidy2000/math/blob/6756dacae59d1d045dadff0fc3f003267098b8e3/research/heraclitus-lyons-thom-noncommuting-trace-coupling-sofic-rooted-network-extension.md) is a distinct case where the joint witness must be retained before a scalar estimate. The constructions here do not transfer any finite marginal envelope to a deterministic orbit.
