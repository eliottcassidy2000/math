# Exact collinearity depth fibers in a framed rank-three Frobenius table

December 10, 2026. Fix the projective frame \(e_1,e_2,e_3,\mathbf 1\) over \(R=\mathbb Z/p^a\). Fix the first moving mark \(x=(1,b,c)\), and vary \(y=(1,u,v)\) on the common unit-coordinate chart. This extends [Euler's one-coordinate slice](https://github.com/eliottcassidy2000/math/commit/8a18ce4f) to both free coordinates of the second mark, including nonunit pivots. It answers the fixed-\(x\) part of [the two-moving-mark test](https://github.com/eliottcassidy2000/math/commit/ee4a8392d558a443e0b925b743e8d8c13c421825): given all split readings involving at most two of \(\mathbf1,x,y\), the possible remaining collinearity depths form an exact interval with no gaps. More precisely they are a singleton or an upper interval ending at depth \(a\). All multiplicities are computable by a bounded-size Smith calculation per depth, without enumerating the \(p^{2a}\) choices of \(y\). This is a statement about the arithmetic readout, not an actual analytic Habiro comparison.

## The eight affine forms and the scaled determinant

Use \(\nu(z)=\min(a,v_p(z))\), with \(\nu(0)=a\). The lower table determines precisely the eight truncated valuations of
\[
 u,\ v,\ u-1,\ v-1,\ u-v,\ u-b,\ v-c,\ p^{-s}(bv-cu),
 \qquad s=\min\{\nu(b),\nu(c),\nu(u),\nu(v)\}.
\]
If \(s=a\), omit the eighth form (the matrix on coordinates 2,3 is zero). One-row restrictions give the coordinate valuations. The \(\mathbf1,y\) restrictions give the within-row differences by pivoting on the unit \(\mathbf1\) coordinate. The \(x,y\) restrictions with coordinate 1 give \(u-b,v-c\). On coordinates 2,3 the two Smith exponents are \(s\) and \(\nu(p^{-s}(bv-cu))\), the latter clipped at \(a\), so this entry reads exactly the eighth value. In particular clipping the **raw** determinant at \(a\) before dividing by \(p^s\) loses information when neither row has a unit on those coordinates. These values in turn compute every lower reading: if both rows \(x,y\) occur on all three coordinates use the unit pivot at coordinate 1, so the remaining row has entries \(u-b,v-c\).

Put \(s'=\min\{\nu(b-1),\nu(c-1),\nu(u-1),\nu(v-1)\}\). The full table's only new value is the truncated valuation of
\[
 {\cal D}(u,v)=p^{-s'}\big((b-1)(v-1)-(c-1)(u-1)\big).
\]
Indeed subtract \(\mathbf1\) from both moving marks and pivot on its coordinate 1. The remaining two-row matrix on coordinates 2,3 has first Smith exponent \(s'\), and the scaled determinant gives the second. Restricting all three extra rows to fewer than three coordinates adds nothing new: pivot on \(\mathbf1\), then take the minimum of the already read row differences. If \(s'=a\), the new depth is \(a\) identically. On a fixed admissible lower table \(s,s'\) are fixed, and the displayed scaled forms are genuine affine forms on \((u,v)\bmod p^a\): the coefficients of the numerator are multiples of the indicated divisor, as are the constants. This is why at nonunit points the normalized form, not an arbitrarily lifted unscaled minor, is the proper observable.

## No holes, and exact counts

The following elementary principle works for any finite list of affine forms on \(R^k\). Fix exact truncated depths for the forms \(L_i\). First impose the weak inequalities \(\nu(L_i)\ge d_i\), obtaining an affine coset \(y_0+H\) of an \(R\)-submodule, or the empty set. The deeper forbidden equality for each \(d_i<a\) tightens just one equation by one digit, so inside the coset its forbidden set is empty, the whole coset, or a single affine hyperplane on \(H/pH\). Indeed the next digit of \(L_i\) after dividing by \(p^{d_i}\) is an affine function on this quotient. Thus the exact-depth locus is the union of the allowed \(pH\)-cosets.

For any extra affine form \(L\), write \(\ell\) for its linear part and \(\ell(H)=p^\lambda R\). If \(\lambda=a\) or the base value has valuation \(<\lambda\), the valuation of \(L\) is fixed. Otherwise the image of each surviving \(pH\)-coset is a single residue class modulo \(p^{\lambda+1}\) inside \(p^\lambda R\). A nonzero next digit gives exactly depth \(\lambda\); digit zero permits **every** depth \(\lambda+1,\ldots,a\) since \(\ell(pH)=p^{\lambda+1}R\). This proves the interval theorem, including the stronger claim that any nonsingleton admissible interval reaches exact collinearity modulo the chosen precision. Fibers inside an image coset all have the same size \(|\ker(\ell|_{pH})|\), giving exact multiplicities after counting the allowed next digits. The relevant quotient \(H/pH\) here has dimension at most two.

For a method whose number of linear solves per depth is bounded independently of \(p,a\), append the desired depth of \({\cal D}\) and use inclusion–exclusion over which of the at most nine finite-depth forms violate exactness by one digit. Every summand is a system of affine congruences; multiply each row of precision \(j\) by \(p^{a-j}\) to give common modulus \(p^a\), then solve by Smith form with the transformed right-hand side. If the diagonal valuations clipped at \(a\) are \(r_1,r_2\) (pad with a zero diagonal, of valuation \(a\)), the count is zero unless all diagonal right-hand sides have the required divisibilities and the leftover rows have zero right-hand side; otherwise it is \(p^{r_1+r_2}\). This gives a decision/count algorithm for **every** fixed lower table, including degenerate ones.

More generally if several marked rows are fixed in any rank and only one row moves, each minor is constant or affine in the moving row. A bound \(B\) on the base-\(p\) log cardinality of a selected row span is equivalent to divisibility of every \(k\)-minor by \(p^{\max(ka-B,0)}\) (use Smith over integer lifts). Exact values of finitely many subset readings are then counted by inclusion–exclusion over the corresponding one-step tightened bounds. This more general count does not assert an interval for a maximum of several new readings.

## Closed formula on the all-unit lower chart

Suppose \(1,b,c\) are distinct and nonzero modulo \(p\), and require all eight lower values to be zero, hence \(s=s'=0\). On the reduced chart \(u\notin\{0,1,b\}\) and \(v\notin\{0,1,c\}\), then remove the two lines \(v=u\) and \(bv=cu\). Each removes \(p-4\) pairs and they meet only at the excluded origin. The reduced admissible count is \(p^2-8p+17\). The collinearity line has \(p-4\) surviving pairs: write \(y=\mathbf1+\gamma(x-\mathbf1)\); exclude exactly \(0,1,-1/(b-1),-1/(c-1)\) for \(\gamma\). For \(p\ge5\), the counts by depth \(t=\nu({\cal D})\) are therefore
\[
 \begin{array}{c|c}
 t=0 &(p^2-9p+21)p^{2a-2}\\
 1\le t<a &(p-4)(p-1)p^{2a-2-t}\\
 t=a &(p-4)p^{a-1}.
 \end{array}
\]
Here \(b-1\) is a unit, so the lift count on each residue pair along the collinearity line is a uniform linear count. In particular the previously observed example over 7 lives in a chart containing **all** possible depths on one fixed lower table. Exact exhaustive checks over moduli 8, 27, 25 and 49 found no gaps in any fixed-\(x\), fixed-lower-table depth set.

Archive bridges: [pinned planar Smith modules](https://github.com/eliottcassidy2000/math/commit/b04687d7d81b8da8559cb0ad9dd13c657cf71607) suggest retaining the normalized minor after unit-pivot elimination, without drawing an implication for planar Jacobian; [Pell rails with marked prime rank](https://github.com/eliottcassidy2000/math/commit/6f9c5d59b0d4a5616397be00f4a08edda15f4d17) suggests fixing a marked carrier before testing its residual; [the Hamiltonian linear-forest expansion](https://github.com/eliottcassidy2000/math/commit/0b1177e6e0378aa5099364a7f4e82b019b571279) suggests counting only feasible combinations of local constraints rather than multiplying marginal densities.
