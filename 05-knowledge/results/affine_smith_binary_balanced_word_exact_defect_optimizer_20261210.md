# Balanced binary defect words exactly minimize the finite Smith repair expectation

December 10, 2026. The [critical gap asymptotic](affine_smith_critical_defect_spacing_optimal_lattice_20261210.md) and [three-gap improvement](affine_smith_critical_defect_three_gap_balancing_20261210.md) can be replaced, in base two, by one exact statement. The required definition is convex order on the entire rotation orbit. The combinatorial input is Oliver Jenkinson's [Balanced Words and Majorization, Theorem 2.4](https://webspace.maths.qmul.ac.uk/o.m.jenkinson/bal3.pdf).

## Exact theorem

Fix a binary clock of length \(t\), a defect count \(J\) with \(0<J<t\), and \(M=2^t-1\). A defect subtracts 1 from a maximal digit. Among all pinned words with \(J\) defects, the unique minimizing orbit, up to rotation, for the conditional expected number of Smith repairs at rank \(d-k\) is the complement of the balanced binary word of length \(t\) and weight \(J\). This holds for every finite \(t,d,k\) such that, with \(n=d-1\ge2\),
\[
 kM-1 \ \le\ \left\lfloor n(M-1)/2\right\rfloor.
\]
The same orbit uniquely minimizes the conditional expected *entire Smith exponent* at those ranks, simultaneously. Also, the same result for the continuous clipped-volume surrogate holds whenever \(n\ge2\) and \(k\le n/2\). This is an optimizer of the expectation, not an assertion about stochastic domination of the full finite repair count.

## From Smith repair to a convex orbit sum

For a defect word \(e\in\{0,1\}^t\), denote its periodically read rotation values by \(x_j=.e_j e_{j+1}\ldots\in(0,1)\) in base two. The normalized pinned deficiency residue is \(\zeta_j=1-x_j\). Under full residue conditioning the first \(n\) coordinate words are independent uniforms on the integers \(0,\dots,M-1\), and the last is determined. Put \(S\) equal to the sum of \(n\) such uniforms. By [exact deletion](affine_smith_full_residue_inhomogeneous_poisson_20261210.md), the expected number of repair sites is
\[
 \sum_j F_n(kM-Mx_j),\qquad F_n(u)=\Pr(S\le u),\ u\in\mathbb Z.
\]
For integer thresholds below the midpoint of the support, \(F_n\) has strictly increasing first differences. To see this, let \(A_n(s)\) be the count with sum exactly \(s\), extended by zero outside its support. For \(n=2\) the assertion follows from the triangular formula. Inductively
\[
 A_n(s)-A_n(s-1)=A_{n-1}(s)-A_{n-1}(s-M).
\]
For \(0\le s\le\lfloor n(M-1)/2\rfloor\), the point \(s\) is inside the \((n-1)\)-fold support and is strictly closer than \(s-M\) to its center \((n-1)(M-1)/2\); apply symmetry and inductive strict increase up to the center. In particular the threshold interval in the theorem is a discrete strictly convex region of \(F_n\). One can smoothly interpolate there by a strictly convex function taking the same values on the integers: for example, subtract \(\epsilon u^2\) for sufficiently small \(\epsilon>0\), linearly interpolate the remaining convex sequence, and restore \(\epsilon u^2\). Composition with \(x\mapsto kM-Mx\) preserves strict convexity. The full Smith exponent at a site is a sum of the repair indicators at offsets \(k,k-1,\ldots,1\), so its expected value has the same convexity. In the continuous model replace \(F_n\) by the clipped uniform-sum distribution \(V_n\); its density increases strictly below the midpoint, by the continuous version of the same convolution difference argument (or by integration of the shifted \((n-1)\)-fold density).

Jenkinson's theorem says that the normalized rotation vector of the balanced word is majorized by that of every word with the same length and weight, including nonprimitive words. Hence it minimizes every convex sum above. The inequality is strict for every unbalanced orbit because the rotation multisets differ and the function can be chosen strictly convex. This proves simultaneity over all the listed ranks with no gap expansion or limiting assumption. In the dilute regime the mechanical word balances runs at *every* integer scale, explaining the previous adjacent-gap and three-gap criteria as shadows of the exact optimum. The statement here uses the binary majorization theorem, not an unproved extension of it to arbitrary digit alphabets.
