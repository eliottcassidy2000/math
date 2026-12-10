# The capped prime-contact seam has an exact rank jump and all signs still alternate

December 10, 2026. Completes the [uncapped signed spectrum](harmonic_uniform_arity_signed_spectrum_exterior_balance_20261210.md) and Euler's capped high-frequency result. A cap below the hyperbolic crossing does not merely bound the rank: its rank is exactly \(r-1\). Above the crossing the rank is infinite, and *every* nonzero mode remains simple and alternating by magnitude, not just the signed tails.

Fix the pure arity \(r\ge2\), \(m=r-1\), \(L=\log C>0\), and restrict the pair readout on labels \(s,t\in[1,B]\) with \(b=\log B\in(0,L]\). The unmarked remaining factors are still integrated over their full allowed range, so this is the compression of the pair-mean kernel \(V_{r-2}(C/(st))\), not a filter discarding a sample with one prime above \(B\). If \(b\le L/2\), the compressed operator has exactly \(m\) nonzero eigenvalues. If \(b>L/2\), it has infinitely many. In either case their magnitudes are strictly decreasing and signs are \(+,-,+,-,\ldots\), starting at the Perron mode.

## A strict minor criterion under \(m\) integrations

After the logarithmic coordinate change, the compression (up to the scalar \(\sqrt C\)) is \(T_b=P_b R A P_b\), where \(R\) reflects in \(L/2\), \(P_b\) restricts to \((0,b)\), and \(A\) is the composition of \(m\) ordered exponential integrations from the [finite-seam differential model](harmonic_uniform_arity_giant_exact_volterra_spectrum_20261210.md). For strictly ordered \(k\)-tuples \(z,u\) in \((0,L)\), the minor \(\det(A(u_i,z_j))\) is nonnegative and, away from equalities, is positive exactly if
\[
 z_i<u_i\quad(1\le i\le k),\qquad
 u_i<z_{i+m}\quad(1\le i\le k-m).
\]
For one integration, remove exponential row and column factors: the matrix is made of successive initial segments of ones, and the criterion is strict interlacing. Induct by the integral Cauchy–Binet formula. Apply the first integration from \(z\) to \(w\), and the other \(m-1\) from \(w\) to \(u\). The admissible interval for \(w_j\) has lower bound \(\max(z_j,u_{j-m+1})\) and upper bound \(\min(z_{j+1},u_j)\), omitting out-of-range indices. They are all nonempty exactly under the displayed inequalities, since both tuples are strictly ordered. The \(w_j\)'s are ordered automatically by the interlacing with \(z\), and the open choice has positive measure. This proves both the necessity and sufficiency.

## Support of every compressed compound

In the \(k\)-th compound of \(T_b\), reverse the rows so that their argument \(u_i=L-x_{k+1-i}\) is increasing. The sign is then \((-1)^{k(k-1)/2}\) times a nonnegative determinant kernel. Its row at the ordered input \(x\) can be nonzero if and only if
\[
 x\in \Omega_k=\{0<x_1<\cdots<x_k<b,\quad
                  x_{m+1}>L-b\text{ when }k>m\}.
\]
Indeed the strict criterion asks for a tuple \(z\) in \((0,b)\) with \(z_j<u_j\) and \(z_j>u_{j-m}\) if \(j>m\). Those intervals admit a strictly increasing choice exactly when \(u_{k-m}<b\) (automatic for \(k\le m\)). For existence one can interpolate strictly within the intervals using increasing interpolation fractions: their left and right endpoints are nondecreasing, and the right endpoint exceeds the left at every index. This choice stays valid for all \(x'\) sufficiently close to \(x\).

Thus the squared compound kernel is strictly positive in a neighborhood of the diagonal at every \(x\in\Omega_k\), by integrating the product of its two same-sign minors over a common open set of \(z\)'s. Outside \(\Omega_k\) the row vanishes almost everywhere. When nonempty, \(\Omega_k\) is convex and connected, so this local positivity links it by powers of the kernel. The same compact positive-operator argument as for the uncapped spectrum makes the top eigenvalue of the squared compound simple, with positive eigenfunction on its support. Consequently there are no equal nonzero eigenvalue magnitudes straddling any compound boundary. And the sign of the \(k\)-fold top product is \((-1)^{k(k-1)/2}\), hence the ratio for successive \(k\)'s gives alternating signs. If \(b\le L/2\), \(\Omega_k\) is empty precisely for \(k>m\), proving exact rank \(m\). If \(b>L/2\), one can put all coordinates in \((L-b,b)\) at any order \(k\), giving infinite rank and all the stated sign information.

The cut at \(B=\sqrt C\) is therefore a strict change in how many orders of comparison survive; it does not change the orientation rule on the orders that do survive.
