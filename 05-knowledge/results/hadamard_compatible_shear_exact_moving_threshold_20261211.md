# Exact moving threshold for the strict compatible-shear quartet

For a fixed consecutive compatible bank \(iD+\lambda i(i-1)\), suppose the second-scale cost has one winning quartet, strictly above all single horizontal costs. This holds for each fixed nonzero \(\lambda\) in all sufficiently long fixed banks by the [quarter-grid theorem](hadamard_cubic_gonality_penalty_exact_four_mark_dual_20261211.md); it excludes tied, lower-dimensional-face cases. Then the **finite-\(D\)** normalized Haar threshold is exactly one radical computed from four rows. Centering on it gives a relative cubic law all the way down to arbitrarily small surplus, avoiding the additive error of the second-scale limit.

Let \(z=D(x_1-x_0)\), use variables \(V=(x_0,z,b_0,b_1)\) in \(D^{-1/2}\) units, and write \(r_i=\lambda i(i-1)\). A marked ray has normalized horizontal and sheared vertical coordinates
\[
 x_i=x_0+iz/D,\qquad
 b_i=(1-i)b_0+i b_1+i(i-1)z+r_i(x_0+iz/D).
\]
On the winning quartet choose signs \(s_i=-\operatorname{sgn}(\mu_i)\), where \(\mu_i\) are divided-difference weights in ascending mark order. Make the four-by-four matrix \(L\) with row \(x_i+s_i b_i\) in the variables \(V\). Define
\[
 F(V)=x_0(x_0+z/D)+((x_0+z/D)b_0-x_0 b_1)/D,\qquad
 H=L^{-1}\mathbf1 .
\]
For all sufficiently large \(D\) (fixed bank), the exact first budget in normalized units for the all-distinct branch is
\[
 \tau_* = F(H)^{-1/2}.
\]
Set \(V_*=\tau_* H\) and let \(a_i=\nabla F(V_*)\cdot L^{-1}e_i\), which are all positive. If \(\epsilon=D(\tau-\tau_*)>0\) is sufficiently small, uniformly as it tends to zero and \(D\to\infty\),
\[
 D^6 P_D(\tau)=
 \frac{(2/\tau_*)^3}{6\zeta(2)|\det L|\prod_i a_i}\,
 \epsilon^3\bigl(1+O_{J,\lambda}(\epsilon)\bigr).
\]
The coefficient here is computed at the actual finite \(D\). It converges to the earlier [strict-quartet constant](hadamard_cubic_certificate_haar_mass_large_banks_20261211.md), but using the limiting center in place of \(\tau_*\) would be invalid for microscopic surplus. This is about real Haar lattices, not an arithmetic sample.

## Positivity makes the exact center global within the onset chart

The [determinant-one frame result](hadamard_irregular_shear_bank_exact_quadratic_defect_20261211.md) gives the exact progression of the physical vectors in this chart. The condition on its first determinant is \(F(V)=1\). The limiting row matrix is invertible: after replacing the first column by that column minus \(\lambda\) times the second, its columns are \(1,\ s_i i(i-1),\ s_i(1-i),\ s_i i\). Multiplying rows by the four signs shows its determinant in magnitude is \(S\Delta\), where \(S=\sum|\mu_i|\) and \(\Delta\) is the quartet Vandermonde. Its inverse expresses \(x_0\) as \(\sum_i|\mu_i|(LV)_i/S\). In particular the limiting determinant derivatives in quartet-width coordinates are \(2|\mu_i|/S>0\).

With \(LV=\tau\mathbf1\), the determinant condition immediately gives the radical. The solution tends to \(V=(1,-\lambda,0,0)\). Expanding the equalities and \(F=1\) after this constant order recovers the four saturated second-scale equations, whose unique solution is the minimizing quadratic and \(C\). Therefore \(\tau_*=1+C/D+O(D^{-2})\); the four signs and all other strict inequalities are correct for sufficiently large \(D\), because their limiting second-scale values are strict. Conversely any solution with budget up to this center is trapped in the same chart and converges in the second-scale coordinates to that unique minimizer. This is the usual compactness trap: the compatible error at a third mark pins \(z=-\lambda+O(D^{-1})\), and the first two marks pin \(b_0,b_1=O(D^{-1})\); any limit at budget at most \(C\) then solves the minimax at equality. On the trapped region every quartet-width derivative of \(F\) is positive. Consequently lowering any of the four widths from their common value, keeping all four at most \(\tau\le\tau_*\), cannot raise \(F\) to one. This proves the exact threshold, not just a witness at the radical.

## Relative mass at that center

Write the four inward slacks as \(\ell=\tau\mathbf1-LV\ge0\). The normalized basis coarea density before this change is \(D^{-3}dV\,\delta(F(V)-1)/\zeta(2)\): the two physical vector scalings supply \(D^{-2}\) and \(dx_1=dz/D\) another \(D^{-1}\). Changing to slacks multiplies by \(|\det L|^{-1}\). Put \(\sigma=\tau-\tau_*\). The positive derivatives force every slack to be \(O_{J,\lambda}(\sigma)\), and the exact degree-two determinant equation gives
\[
 \sum_i a_i\ell_i=(2/\tau_*)\sigma+O_{J,\lambda}(\sigma^2).
\]
The derivatives and their inverses are uniformly bounded for large \(D\). Scaling by \(\sigma\) and solving for one slack gives the simplex density \((2/\tau_*)^3/(6\prod_i a_i)\) with relative error \(O_{J,\lambda}(\sigma)\). Other marks and opposite signs stay strict for small \(D\sigma\) by the trapped second-scale solution. This yields the stated uniform relative formula, or the stronger local relative error \(O_{J,\lambda}(\sigma)\) while all active signs remain fixed. Since \(\prod|\mu_i|=\Delta^{-2}\), taking \(D\to\infty\) gives \(S^3\Delta/(12\zeta(2))\) from the exact finite-\(D\) coefficient.

The companion numerical replay evaluates the radical and coefficient on 15 fixtures with positive and negative curvature. The proof of exactness, sign stability and the relative estimate uses the linear rows and coarea determinant, not the numerical fixtures.
