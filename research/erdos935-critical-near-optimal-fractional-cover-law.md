# At the split threshold, near-optimal banks obey a fractional-cover law

The [strict split volume](https://github.com/eliottcassidy2000/math/commit/fa988ce87c1b999c0ad6cae697cd336c03c0a531) has isolated maxima and Gaussian imbalance directions. At the critical spacing \(s=e^{-\delta}=1-1/r\), [Euler's critical maximizers](https://github.com/eliottcassidy2000/math/commit/7327e61fbda28134142f085370784db29ae55038) instead form a union of intersecting faces. Their intersections change the power of the near-optimal volume and sometimes produce a logarithm.

Take \(k\ge 2r,\ r\ge2\), fixed surplus \(Z>0\), and Lebesgue measure on the \(k-1\) surplus gaps \(z_i\ge0,\ \sum z_i\le Z\). Let \(N=k-2r+1\) be the number of interior cuts. Then
\[
 \operatorname{Vol}\{U_*-U\le\epsilon\}
 \asymp \epsilon^{2(r-1)+\tau}(\log(1/\epsilon))^d .
\]
The implied constants may depend on \(k,r,Z\). The exponents \((\tau,d)\) are:
* \(N=1\): \((0,0)\). \(N=2\): \((1,1)\) for every \(r\).
* \(r=2,\ N\) odd: \((\lfloor N/2\rfloor,0)\); \(r=2,\ N=2j\): \((j,j)\).
* \(r=3,\ N=4\): \((2,1)\).
* All other \(r\ge3,\ N\ge3\): \((N/2,0)\).

In particular the seven-probe two-hit bank has order \(\epsilon^4(\log(1/\epsilon))^2\) at the threshold, not the power \(\epsilon^{11/2}\) in the strict split regime. This is an order law, not a leading constant.

## The critical defect is comparable to a pair-occupancy polynomial

Put \(B=\{1,\ldots,r-1\}\cup\{k-r+1,\ldots,k-1\}\) and \(I=[r,k-r]\). Uniformly on the entire surplus simplex,
\[
 U_*-U(z)\asymp \sum_{i\in B}z_i+
       \sum_{\substack{i<j,\ i,j\in I\\j-i<r}}z_i z_j .
\]
For the upper bound, use the [window overlap polynomial](https://github.com/eliottcassidy2000/math/commit/aebe88d9926d8655d11e139a28d3365950461b26) in the variables \(1-e^{-z_i}\). Constant terms cancel; the coefficient of an interior linear term vanishes at the threshold. Every surviving term of degree at least two has its indices in one window or hull of at most \(r\) consecutive gap positions. If it avoids \(B\), it therefore contains an interior conflicting pair. Also \(1-e^{-z_i}\le z_i\).

For the lower bound, shortening a boundary gap uniformly improves the score by at least a constant times its surplus. Match each hull covering that gap to its leftmost window at the left boundary and its rightmost window at the right boundary. With all gap factors in \([s e^{-Z},s]\), every paired coefficient is separated from zero, and any unmatched window is strictly positive. For a conflicting pair \(i,j\), keep their total surplus \(p=z_i+z_j\) fixed. The varying part of the score is \(s(Ae^{-z_i}+Be^{-(p-z_i)})\), with nonnegative coefficients whose sum is uniformly bounded below: the sets of positive windows containing the two indices differ when \(k\ge2r\), and the window-hull matching dominates every negative term by a strictly positive margin. Its second derivative in \(z_i\) is uniformly positive. The chord to the two endpoints exceeds the score by at least \(c z_i z_j\), and endpoint scores cannot exceed \(U_*\). Thus the defect separately bounds each indicated summand, hence their finite sum. This proof is uniform even when multiple maximizing faces meet.

## Logarithmic coordinates and the cover face

Cube bounds above and below the simplex suffice. The \(2(r-1)\) boundary coordinates contribute a factor of order \(\epsilon^{2(r-1)}\). Replacing the interior sum by the maximum over its finitely many edges changes only constants in the threshold. After scaling an interior cube to the unit cube, write \(z_i=e^{-y_i}\), \(y_i\ge0\). The pair thresholds give \(y_i+y_j\ge T=\log(1/\epsilon)+O(1)\) on edges \(j-i<r\). The volume in these coordinates is a Laplace integral with density \(e^{-\sum y_i}\).

Let \(P\) be the fractional vertex-cover polyhedron of the path power: \(x_i\ge0,\ x_i+x_j\ge1\) on its edges. Let \(\tau=\min_P\sum x_i\) and let \(d\) be the dimension of the minimizing face. Then the interior volume is \(\asymp e^{-\tau T}T^d\). Indeed after \(y=Tx\), the density is \(T^N e^{-T\sum x_i}\). The volume of the strip \(\sum x_i\le\tau+\eta\) in \(P\) is of order \(\eta^{N-d}\) for small \(\eta>0\): a bounded polyhedral truncation has all its vertices outside the minimizing face a fixed height above it, giving a tube of radius \(O(\eta)\); for the lower bound, convexly combine a relatively open patch of the minimizing face with a ball in the interior, using a weight of order \(\eta\) on the ball in the normal directions. Integrating the strip volumes gives the stated power of \(T\). Fixed multiplicative threshold changes add only \(O(1)\) to \(T\).

## Compute the cover face

For a two-hit bank the graph is an ordinary path. An odd path of \(2j+1\) vertices has a matching of size \(j\) leaving any specified odd vertex unmatched. At optimum each such odd coordinate must be zero, hence each even coordinate is one. For an even path of \(2j\) vertices, the consecutive matched pairs are tight, and the odd coordinates range over \(0\le x_1\le x_3\le\cdots\le x_{2j-1}\le1\), giving dimension \(j\).

For \(r\ge3\) adjacent triples are triangles. Disjoint adjacent edges and triangles covering the vertex set certify \(\tau=N/2\) for \(N\ge2\); a tight triangle forces its three coordinates to \(1/2\). For odd \(N\ge3\), any adjacent triple starting at an odd index can be so completed by edge pairs, and such triples cover every vertex. For even \(N\ge6\), use two adjacent triples (the first with odd start and the second with even start), filling the three intervening or exterior even-length runs by edge pairs. Every vertex can be included in such a triple, so again the face is a point. For \(N=4,r=3\), the only missing edge is between the endpoints; using both perfect matchings forces the coordinates \((x,1-x,1-x,x)\), \(0\le x\le1/2\), giving one logarithm. Adding the endpoint edge when \(r\ge4\) forces \(x=1/2\). The single edge and isolated vertex cases give the stated small exponents.

This is the same named-overlap principle as the [Collatz first-hit mark](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42) and [wired tensor seam](https://github.com/eliottcassidy2000/math/commit/330c78fad82890eb3f2026e0e567236eaae27b73), but now a fractional cover of the conflict graph is the invariant controlling volume. The [paley carry frame](https://github.com/eliottcassidy2000/math/commit/6449c028342225c330dddd890c5aad4833f87034) is another case where keeping which contacts overlap, not just their aggregate count, controls the next scale. No pointwise prime theorem is asserted.
