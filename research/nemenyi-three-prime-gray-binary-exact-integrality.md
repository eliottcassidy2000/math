# Three-prime gray-to-binary integrality through common phase rounding

The [2qr forced-mask minimum cut](https://github.com/eliottcassidy2000/math/commit/542e1b79b093dd252824e0be39cebecc76d4da1f) was stated for binary cells. It extends to rational gray cells [0,1] with **zero integrality gap**, for arbitrary forced-ones sets on the two CRT sheets. The arithmetic restriction to rational cells matters: over arbitrary real coefficients a single complex Fourier constraint does not imply the CRT additive difference.

Proof. By the preceding cyclotomic basis theorem, a feasible rational difference has form d_ij=u_i−z_j ∈[−1,1] with rational potentials. For a fixed d, the minimum sheet mass at a site is

* no forced sheet: |d|;
* only sheet0 forced: 2−d, requiring d≥0;
* only sheet1 forced: 2+d, requiring d≤0;
* both forced: 2, requiring d=0.

These follow by minimizing the two sheet entries with their fixed difference and required forced values. Every minimum is feasible in [0,1].

Choose a common θ uniformly in [0,1), and round both potential shores via u_i'=floor(u_i+θ), z_j'=floor(z_j+θ). For each pair, d'=u_i'−z_j' is integral in [−1,1], has E[d']=d, and cannot reverse the sign of d (monotonicity of floor). In particular d=0 stays exactly zero. Every forced compatibility survives. Furthermore E|d'|=|d| by sign preservation, and the other local costs are linear in d. The expected total minimum sheet cost of the rounded mask is therefore precisely the gray cost. For some θ the binary sheet assignment attaining its local costs has no larger total cost. It is Fourier-blind, since its difference remains additive and rational. The other inequality is trivial because binary masks are allowed gray masks. Thus optima coincide, and every optimal gray mask's common-phase rounding is optimal almost surely (as the expected value is the optimum and every outcome is feasible).

This rounding is constructive in q+r events: only the fractional parts of the row and column potentials can change a rounded difference as θ varies. The resulting binary solutions are exactly included in the stripe-or-mixed census. Extra 2-power or q/r-power residue fibers can be rounded independently and retain zero gap. Moreover arbitrary nonnegative rational site weights (costs of setting a particular sheet cell to one) preserve the result: without forced cells the minimal weighted cost is c0 max(d,0)+c1 max(−d,0), with forced sheet0 it is c0+c1(1−d), and symmetric on sheet1. All are linear on each fixed sign and retain expected cost.

Example: at N=30 the earlier forced six-cell pattern has exact gray optimum six as well, not merely a binary construction. More broadly this converts arithmetic harmonic closure into a common carry-phase inequality, rather than an opaque integrality claim about a solver.

Roots: Zeckendorf/Ferrers phase chambers, prior threshold interval coloring and common-carry CRT, and the tournament signed two-shore pivot. This is an exact finite arithmetic tensor-to-cut bridge, separate from the unproved prime-gap phase constraints.
