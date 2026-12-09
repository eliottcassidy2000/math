# Exact first aperture wall for the matched cubic comparison

**Proved.** For the cubic standard factor \(A\) and the conductor-25 Dirichlet benchmark \(R\) from the [kickoff](README.md), the form \(Q_A-Q_R\) is nonnegative for every real test supported in an interval of length \(L\) exactly when \(L\le\log9\). It is strictly positive uniformly there. For every \(L>\log9\) the same 16-packet pattern gives a smooth negative witness for the **difference**. This is not a negative witness for \(Q_A\) or an off-line zero. The [integer replay](JOINT-CLOCKS.js) constructs both certificates.

## 1. The upper certificate couples two prime clocks

For \(L\le\log9\) the only nonzero Euler differences are at \(2,3,8\), with positive values \(\log2,\log3,\log2\). The supported comparator is \(Q_A-Q_R=\delta\|f\|_2^2-\langle Bf,f\rangle\), where \(\delta=\frac12\log(108/25)>0.731\), and \(B\) adds the translations in both directions at \(\log2,\log3,\log8\) with weights
\[
 w=\left(\frac{\log2}{2\sqrt2},\,\frac{\log3}{2\sqrt3},\,
             \frac{\log2}{2\sqrt8}\right).
\]
Study the largest window \([0,\log9]\) and extend the shorter tests by zero. To prove \(\langle Bf,f\rangle\le0.715\|f\|^2\), replace the positive weights \(10^6w\) by the rational upward roundings \((245065,317143,122533)\), giving an integer operator \(B_+\). The three weights separately would allow a larger upper bound than the conductor margin; the common certificate is \(g=B_+^{19}1\).

In \(y=e^t\) coordinates the interval is \(1<y<9\). For each iteration the only new breakpoints are the old breakpoints multiplied or divided by \(2,3,8\), plus the fixed endpoints. They are rational numbers, sorted exactly by cross-products, and the values on cells are integers. The replay verifies \(B_+g\le715000g\) and \(g>0\) on all 62 common cells; the largest ratio divided by \(10^6\) is about \(0.7124764\). The weighted Schur inequality follows from
\[
 2|f(x)f(y)|\le |f(x)|^2g(y)/g(x)+|f(y)|^2g(x)/g(y)
\]
for each translated pair. Thus \(Q_A-Q_R>0.016\|f\|^2\) on this aperture. The log/sqrt roundings in the script can be checked by the logarithm series described in the kickoff. Unlike rounding the shifts on a uniform mesh, the step certificate is a calculation on the exact operator.

## 2. Why the proof breaks sharply after the second 3-period

For any \(L>\log9\), put identical tiny disjoint \(L^2\)-normalized smooth packets around the following centers \(\log(2^i3^j)\), shifted into the interior of a window with width between \(\log9\) and \(\min(L,\log11)\):
\[
 (i,j)=(0,0),(1,0),(0,1),(3,0),(2,0),(1,1),(-1,1),(0,2),
 (3,-1),(2,-1),(-1,2),(-3,2),(4,-1),(-2,2),(-3,3),(4,-2).
\]
The respective amplitudes are
\[
 74,70,100,46,54,63,57,65,36,35,55,24,15,26,10,6.
\]
Packet supports can be chosen so narrow that the only surviving translated overlaps are actual edges; the possible accidental nonzero gaps form a finite set. At \(9\) the Euler difference is zero exactly, and no \(11\) term enters this chosen support. The unordered edge amplitude sums in the three shift directions are \(30873,25321,4964\) and the squared norm is \(44010\). The upward Rayleigh quotient of \(B\) is therefore
\[
 \frac{2(30873w_1+25321w_2+4964w_3)}{44010}>0.736
      >\delta.
\]
The vector actually yields about \(0.7364000\). The endpoints with ratio \(9\) can participate only when the common window exceeds \(\log9\). This is an exact finite packet obstruction to the *conductor-only benchmark*, not an assertion about any single cusp or local orbit in isolation.

## 3. The right next quantity: strict spectral slack of the reference

For each fixed finite \(L\), the matched Dirichlet reference has a **strict uniform slack**
\[
 Q_R(f)\ge \kappa(L)\|f\|_2^2,\quad \kappa(L)>0,
\]
though the following proof does not give a useful numerical \(\kappa\). With fixed support, all nonzero Euler translations form a finite bounded quadratic form on \(L^2(0,L)\). The constant and gamma terms, in Fourier coordinates, have a real multiplier \(\log(2+|\tau|)+O(1)\) for the degree-two reference. Thus a normalized sequence with \(Q_R\to0\) has uniformly small Fourier tails (tail bound \(O(1/\log T)\)). Truncating Fourier to a finite band maps \(L^2(0,L)\) into a compact operator on the finite time interval, so the sequence has a strongly \(L^2\)-convergent subsequence with unit limit. Dirichlet GRH writes \(Q_R\) as a sum of positive point evaluations at ordinates. Each such evaluation is continuous under \(L^2\) convergence on the fixed support, hence the limit transform vanishes at all the sampled ordinates.

For the last step, take any one of the benchmark Dirichlet functions and account for distinct zeros. The usual order-one zero count with multiplicity alone is not sufficient if multiplicities are unbounded. One can use the standard GRH Littlewood estimates for a fixed primitive Dirichlet \(L\): the multiplicity at height \(T\) is \(O(\log T/\log\log T)\), by bounding the jump of the argument. Together with the \(T\log T\) counting law this gives \(\gg T\log\log T\) distinct ordinates. The Fourier transform of a fixed-support \(L^2\) function is entire of finite exponential type, with \(O(T)\) zeros in disks centered at any one nonzero value, by Jensen. The unit limit cannot have all those zeros. (Equivalently one may use the maximal zero-gap consequence of the same GRH estimate.) This proves strict slack for each aperture, not an all-aperture lower bound.

**Next:** build a quantitative bound for \(\kappa(L)\) or a bound that couples the reference slack to the 16-packet comparison. In particular the negative difference witness only overdraws about \(0.0048\) at \(\log9^+\); if one bounded the reference on just the near-top comparison subspace, it might be cheaper than bounding it uniformly. A fixed-aperture interval/zero-sampling certificate needs a high-frequency gamma error bound, not just eigenvalues of a discretized matrix.
