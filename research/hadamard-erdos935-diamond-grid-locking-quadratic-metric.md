# Cell-scale locking for the quadratic metric model

The [diamond high-resolution rigidity result](https://github.com/eliottcassidy2000/math/blob/6a55efaaf47ffdf4dee46c5afedaee5d6db20a7f/research/erdos935-diamond-high-resolution-interval-rigidity.md) gives interval shape in aggregate. Here is the sharper scale needed for comparison to the **prescribed** uniform grid, as opposed to intervals fitted to a bank. The result is for the flat quadratic metric model, not the full entropy loss.

Let \(g_1,\ldots,g_M\) be fractional assignments on \([0,1]\) with \(\sum_i g_i=1\). Write \(c_i\) for their means and \(D=\sum_i\int g_i(y)(y-c_i)^2dy\), with zero-mass means arbitrary. Put \(\delta=12M^2D-1\). There is a labeling of the uniform grid intervals \(J_i=[(i-1)/M,i/M]\) so that
\[
 \sum_i\|g_i-1_{J_i}\|_1\ll\min(1,M\sqrt\delta).
\]
In particular, relative excess \(o(M^{-2})\) gives alignment in total metric mass, and \(O(M^{-2})\) alone doesn't.

## Monotone transport ledger

Sort the means, put \(\lambda_i=\int g_i\), \(b_i=\sum_{j\le i}\lambda_j\), and \(I_i=[b_{i-1},b_i]\) with midpoint \(o_i\). The sorted interval assignment with the same masses and same target means has cost
\[
 D_*=\sum_i(\lambda_i^3/12+\lambda_i(o_i-c_i)^2).
\]
With \(G_i=\sum_{j\le i}g_j\), summation by parts gives the exact identity
\[
 D-D_* =2\sum_{i<M}(c_{i+1}-c_i)
       \int (y-b_i)(G_i(y)-1_{[0,b_i]}(y))dy .
\]
The integrand is nonnegative. Write \(\eta_i\) for the mass of \(G_i\) to the right of \(b_i\); the same mass is missing on the left. Packing both moved masses next to \(b_i\) shows the integral is at least \(\eta_i^2\). Thus the three contributions to excess are a nonuniform-width penalty, an off-center penalty, and a boundary-crossing penalty. In particular \(\delta\ge0\).

For \(\delta\le 1/(100M^2)\), the identity
\[
 \sum_i(M\lambda_i)^3-M=\sum_i(M\lambda_i-1)^2(M\lambda_i+2)
\]
bounds \(\sum_i(M\lambda_i-1)^2\) by \(M\delta/2\). Hence \(\lambda_i\ge1/(2M)\). From the off-center penalty, \(\max_i|c_i-o_i|\le\sqrt{\delta/(6M)}\), so consecutive means differ by at least \(1/(4M)\). The crossing penalty now gives \(\sum_{i<M}\eta_i^2\le\delta/(6M)\). Taking differences of the cumulative assignments bounds \(\sum_i\|g_i-1_{I_i}\|_1\le4\sum_i\eta_i\le4\sqrt{\delta/6}\).

For the remaining shift from \(I_i\) to \(J_i\), one has \(|b_i-i/M|\le\sum_j|\lambda_j-1/M|\le\sqrt{\delta/2}\). The sum of symmetric differences is at most twice the sum of the boundary shifts, giving the stated bound. For larger \(\delta\), the trivial bound 2 supplies a universal constant.

## Sharpness and interpretation

For even \(M\), assign consecutive intervals of lengths \((1+\epsilon)/M\) in the first half and \((1-\epsilon)/M\) in the second half. Then \(\delta=3\epsilon^2\). For \(0<\epsilon\le1/(4M)\) the displaced boundary strips are disjoint and the aggregate grid discrepancy equals \(M\epsilon/2\). Each interval overlaps its prescribed bin more than any other bin, so permuting labels cannot improve the discrepancy. Choosing \(\epsilon=1/(4M)\) leaves discrepancy \(1/8\) at arbitrarily large \(M\), despite a vanishing relative excess \(3/(16M^2)\). The lost information is a coherent cumulative displacement, not nonlocal shape of individual cells.

This is an exact scalar result. Applying the locking scale to the diamond would require controlling the entropy-to-quadratic error at absolute order \(M^{-4}\) or retaining its correction explicitly; the leading \(1+o(1)\) comparison does not do that. The transport identity identifies which error can survive the passage from local length to registered location.
