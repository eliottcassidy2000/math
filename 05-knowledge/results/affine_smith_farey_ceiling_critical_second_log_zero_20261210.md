# The critical second-log Smith ceiling gauge is zero

December 10, 2026. This closes the equality case in [the second logarithmic threshold](affine_smith_farey_ceiling_second_log_gauge_20261210.md). The essential change is **two stopping thresholds**: an inexpensive threshold first, then a more expensive threshold only inside the small union of cylinders that survived. One fixed threshold cannot simultaneously make the hit cover cheap and the terminal remainder small.

Write \(E\) for the image of irrational densities in one unit band under the mechanical ceiling \(C_p\). For small \(r\) use
\[
 h(r)=\frac{\log\log(1/r)}{\log^2(1/r)}.
\]
Then \(\mathcal H^{h}(E)=0\). Combined with the previous result, the second-log gauge has zero measure for exponent \(\alpha\le1\) and infinite measure for \(\alpha>1\). Adding countably many rational plateau endpoints changes none of this.

## Cover costs and two-stage proof

Use the previous note's two uniform estimates. First, a Farey interval with endpoint denominators \(b,d\) has image cover cost at most a constant times its length multiplied by \(bd\log(b+d)/(b+d)^2\). Second, conditional on any prefix, the probability of the next continued-fraction digit exceeding \(B\ge1\) is at least \(c/B\) for an absolute \(c>0\). Also, for a sufficiently large fixed \(K\), all cylinders at depths \(j\ge J\) with \(\log q_j>Kj\) have total cover cost \(O(e^{-c'J})\). The last assertion follows from the conditional exponential moment of \(\log(a_j+1)\), as in the preceding note, now with the weight \(\log(2q_j)\). We remove these cylinders from consideration but retain their cover.

Take a large constant \(A\). At depths \(J\le j\le M\) stop at the first hit \(a_j\ge A j\). For a remaining hit, the Farey interval between the convergents at depths \(j-1,j\) has ratio \(q_j/q_{j-1}\ge A j\) and \(\log(q_j+q_{j-1})=O(Kj)\). Its image costs at most \(C K/A\) times its length. These intervals are nodes of the Stern–Brocot tree, whose interiors are disjoint or nested; choosing maximal intervals bounds their total length by 1. The first-stage cost is therefore \(O(K/A)\). The union \(U_M\) of all depth-\(M\) cylinders that have not stopped has length at most
\[
 |U_M|\le C_{A,J} M^{-c_1/A};
\]
we may ignore the large-\(\log q\) exclusion in this length bound, since it can only decrease the set of paths still needing coverage.

For \(j=M+2,\ldots,M'\), now stop at the cheaper-to-hit threshold \(a_j\ge A_0 j\) with fixed \(A_0>0\) small enough that \(c_1/A_0>2\). Take \(M\) large enough that \(A_0(M+2)\ge1\). Each second-stage stopping interval again has image cover cost at most \(C K/A_0\) times its length. Crucially the interval between convergents at depths \(j-1,j\) is contained in the *closure of the depth-\((j-2)\) cylinder* of that continued fraction: the depth-\((j-1)\) convergent is an endpoint of its smaller cylinder, and the next convergent lies in that smaller cylinder's closure as well. Thus both belong to the depth-\(M\) survivor cylinder whenever \(j\ge M+2\). Maximal second-stage stopping intervals therefore have total length at most \(|U_M|\), not 1. Their total cost is \(O(K|U_M|/A_0)\).

Finally, the length of cylinders still not stopped at \(M'\) is
\[
 O_{M,A_0}(|U_M|(M')^{-c_1/A_0}),
\]
by multiplying the conditional survival bounds for these later depths. Every one not already discarded has \(\log q_{M'}\le KM'\), so covering their depth-\(M'\) images costs at most \(O(KM')\) times this length, tending to zero for fixed \(M\) as \(M'\to\infty\). This is a cover of *all* paths, not merely the almost-everywhere hit set.

Given a target small cost, first choose \(A\) large, then \(J\) large (also ensuring the cover diameters are small by Fibonacci denominator growth), then \(M\) so the second-stage bill is small, then \(M'\) so the remainder bill is small. The resulting fine cover proves zero measure at equality. The second threshold is allowed to be expensive per cylinder because its total domain was already made small by the first threshold.
