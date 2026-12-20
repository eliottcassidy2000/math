# One nested binary register achieves the sharp diamond constant at every depth asymptotically

The [interval rigidity result](https://github.com/eliottcassidy2000/math/commit/6a55efaaf47ffdf4dee46c5afedaee5d6db20a7f) gives a uniform macroscopic grid in the right coordinate. It is possible to achieve the sharp coefficient using **one fixed binary address**, with no re-optimization when an extra bit is read. Conversely, achieving the sharp coefficient does not fix the microscopic phase of that grid.

Use the [diamond response metric](https://github.com/eliottcassidy2000/math/commit/2d5494949babaf83a1bfa0c125bf4413d011e4f9), \(S=\int_0^\infty A^{1/3}\), \(y=\Phi(v)=S^{-1}\int_0^v A^{1/3}\). Read the first \(B\) binary digits of \(y\) (use the terminating convention at dyadic rationals). Write \(N=2^B\); the last bucket is the default, and the other \(N-1\) give named bands. At large finite \(Z\) the physical read is \(v=Z\min(U,1-U)\); the coefficient below takes the large-\(Z\) limit before the bit-depth limit. Its lost coefficient satisfies
\[
 C_\infty-C_{\mathrm{prefix},B}\ \sim\ \frac{S^3}{12}\,4^{-B}.
\]
Every depth is a literal refinement of the preceding one, including the default bucket: that bucket splits into one new named band and a smaller default. The [arbitrary-label lower bound](https://github.com/eliottcassidy2000/math/commit/29633edd7f009cb369ba14d36719e02b08bed10b) makes this asymptotically optimal even against nonnested banks in the edge model.

## A uniform tail cut charges less than the total grid loss

From \(A(v)\asymp(1+v)^{-4}\) it follows that \(1-\Phi(v)\asymp(1+v)^{-1/3}\). Discard for analysis the last \(K=\lceil N^{1/4}\rceil\) slots. They begin at \(v_K=\Phi^{-1}(1-K/N)\asymp (N/K)^3\). Their actual total loss, including the default, is between zero and \(2\int_{v_K}^\infty J(R_v)\,dv=O((K/N)^3)=o(N^{-2})\): every named bucket only recovers nonnegative information and never recovers more than its full integral.

For a retained slot with endpoints \(v,v+\Delta\), the metric length is \(1/N\), hence \(\Delta/(1+v+\Delta)\ll (1+v+\Delta)^{1/3}/N\ll 1/K\). The band law therefore applies uniformly, with loss \(S^3(1+O(1/K))/(12N^3)\) per slot. Summing \(N-K\) slots and restoring the bounded tail proves the limit. In particular this argument needs no depth-dependent physical truncation.

## Rigidity does not choose the half-cell phase

Compare the unshifted grid to a half-cell shifted bank. The latter has its interior cuts at \((j+1/2)/N\) for \(j=0,\ldots,N-2\), plus the endpoints 0 and 1, so it still has \(N\) buckets and the last is default. Its first cell is half-sized, its last cell is one and a half times ordinary length, and all other cells have length \(1/N\). The same tail estimate and local sum show that it has the same leading constant. But no permutation of the labels makes these two encodings close in aggregate \(L^1(dy)\): each of the \(N-2\) ordinary shifted cells overlaps any one unshifted cell by at most \(1/(2N)\). Including the two end cells, total matched overlap is at most \(1/2+O(1/N)\), and is at least \(1/2-O(1/N)\) by matching in order. The minimum sum of labelwise \(L^1\) differences therefore tends to **1**, not zero. The common limiting center density and the interval-shape rigidity are consistent with this microscopic phase freedom.

This gives a concrete place for the powers-of-four archive connection: a dyadic refinement of a named coordinate halves every metric cell and divides the leading total loss by four. It is the locally quadratic response error that forces the factor, not just the number of bits. The result is for the limiting diamond model, not a bound on actual Erdős #935 prime blocks.
