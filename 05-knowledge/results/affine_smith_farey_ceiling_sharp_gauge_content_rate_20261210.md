# Sharp finite-resolution covering cost for the Smith Farey ceiling

December 10, 2026. The [full gauge series test](affine_smith_farey_ceiling_full_integral_test_20261210.md) determines zero versus infinite measure. In the convergent case there is also an exact order of divergence for the finite-resolution Hausdorff covering budget.

Fix \(p\), a nondecreasing doubling \(F\ge1\), and \(h_F(r)=F(\log\log(1/r))/\log^2(1/r)\) (or an equivalent gauge). Write
\[
 T(J)=\sum_{j\ge J}\frac1{F(j)}<\infty,
 \qquad \mathcal H^h_\delta(E)=\inf_{\substack{E\subset\bigcup U_i\\\operatorname{diam}U_i\le\delta}}
          \sum_i h(\operatorname{diam} U_i),
\]
where \(E\) is the exceptional ceiling over one unit density band. Then as \(\delta\downarrow0\),
\[
 \mathcal H^{h_F}_\delta(E)\asymp_{p,F}
  \frac1{T(\lceil\log\log(1/\delta)\rceil)} .
\]
For example \(F(j)=j^\alpha,\ \alpha>1\) gives a cost of order \((\log\log(1/\delta))^{\alpha-1}\). For \(F(j)=j(\log j)^\beta,\ \beta>1\), the cost is instead of order \((\log\log\log(1/\delta))^{\beta-1}\). This is a statement about adaptive covers, not a fixed mesh.

## Upper bound from the finite reciprocal budget

Use the tail-interval schedule from the series test, now with \(H=T(J)/2\). The cumulative steps \(\Delta_j=1/(H F(j))\) over depths \(j\ge J\) sum to 2. The stopping criterion therefore triggers in finite time just as in the divergent proof. The observed length of active cylinders is bounded by the square of the remaining schedule variable \(y\), and the summation of the individual cover costs is \(O(1/H)\). The terminal cost, retaining explicit dependence on the final depth \(j\), is \(O(1/(H^2 F(j)))\). Since
\[
 T(J)F(J)\ge J\,F(J)/F(2J)\gg_F J,
\]
this terminal cost is \(O(1/(JH))\). The cylinders with exceptionally rapid denominator growth still cost \(O(e^{-cJ})\); nothing in that estimate depends on \(H\), and \(\log B_j=O(j)\) holds since \(H\to0\) and \(F\) is at most polynomial. The image diameters of all these cover intervals are \(O(p^{-\exp(cJ)})\), by the minimum growth of convergent denominators. Taking \(J\) a sufficiently large fixed multiple of \(\log\log(1/\delta)\) therefore gives the upper bound. Monotonicity and doubling imply \(T(CJ)\asymp_{F,C}T(J)\) for every fixed \(C>0\), by comparing sums in fixed-ratio bins (or replacing \(j\) by a constant multiple in the summands).

## Lower bound at resolution \(J\)

For each \(J\) use a different pushed measure, not a fixed Frostman measure. Take the set of slopes with
\[
 a_j\le A\,T(J)\,F(\max\{j,J\})\quad\text{for every }j,
\]
with \(A\) a fixed large constant. It has Lebesgue measure at least \(1/2\): by the uniform upper digit tail and the union bound, the bad measure is at most
\[
 \frac{C}{A T(J)}\left(\frac{J}{F(J)}+\sum_{j\ge J}\frac1{F(j)}\right)
 \ll_F A^{-1}.
\]
Push this Lebesgue restriction through the ceiling. For an interval of length \(r\le\delta\) take \(N=\lfloor\frac12\log_p(1/r)\rfloor\). Its preimage meets at most one Farey cell of order \(N\). If that cell meets the chosen slopes, its denominator ratio is at most the larger of the two nearby continued-fraction digits plus 1, up to a fixed factor. Those digit indices are \(O(\log N)\). Taking \(J=\lceil\log\log(1/\delta)\rceil\) gives \(J=O(\log N)\), so doubling bounds the ratio by \(O_F(T(J)F(\log N))\); the additive 1 is absorbed because \(T(J)F(J)\gg J\). The cell length is at most a constant times this ratio divided by \(N^2\). The pushed mass of any covering interval of length \(r\le\delta\) is therefore \(\le C_{p,F}T(J)h_F(r)\). Summing over a cover and using mass at least \(1/2\) gives the claimed lower budget.

Thus it is the entire *tail* of the reciprocal-depth series, rather than the last scale sampled, that sets the optimal finite budget. The square stopping schedule and the resolution-dependent pushed measure price the same tail from opposite sides.
