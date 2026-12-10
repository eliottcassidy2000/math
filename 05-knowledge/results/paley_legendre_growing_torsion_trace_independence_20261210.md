# Uniform Legendre trace law on growing torsion charts

December 10, 2026. The [marked Legendre law](paley_legendre_marked_joint_trace_independence_20261210.md) extends from fixed finite torsion labels to a growing detector. Fix \(r\) distinct shifts as in that note and choose the finite detector containing their joint \(2^m\)-torsion and, if desired, all distinct endpoint square signs. Write \(G\) for the finite arithmetic image on the open parameter line, \(H\) for the geometric image, and \(C\) for the coset of \(H\) containing rational-point Frobenius. Let \(A\subset C\) be a nonempty \(G\)-conjugacy-stable set of detector outputs and put \(\rho=|A|/|H|\). In the range
\[
 \eta:=\sqrt{\frac{|H|}{\rho p}}=o(1),
\]
the chart has cardinality \(\rho p(1+O_r(\eta))\) and the distribution of the normalized trace vector on the chart differs from product Sato–Tate on all boxes by
\[
 O_r\left(\eta^{1/(r+1)}\right).
\]
In particular this is uniform over **every compatible torsion condition**, even a rare single class, whenever \(m\le(1/(6r)-\epsilon)\log_2 p\). This bound is sufficient rather than claimed optimal; tags of larger mass have the better bound displayed above.

The geometric torsion representation for each curve is trivial mod 2, since all roots are rational on the parameter line, and has determinant 1 by the Weil pairing. Its \(2^m\)-image has size at most \(2^{3(m-1)}\): each successive kernel in \(\mathrm{SL}_2\) between two powers of 2 has order eight. Thus \(|H|\ll_r2^{3rm}\), allowing the bounded additional square tags. All detector sheaves are tame: the torsion and square images are 2-groups, whereas wild inertia is pro-\(p\). Passing to the geometric detector kernel does not shrink the connected \(\mathrm{SL}_2^r\) from the fixed-level proof.

Expand the indicator \(1_A\) into the irreducible characters \(\chi_\pi\) of \(G\), with coefficients \(c_\pi\). Crucially its total rank-weighted cost is
\[
  \sum_\pi |c_\pi|\dim\pi
  \le\Big(\sum_\pi|c_\pi|^2\Big)^{1/2}
      \Big(\sum_\pi(\dim\pi)^2\Big)^{1/2}
  =\sqrt{|A|}.
\]
Here the arithmetic group order cancels exactly, so there is no penalty for a large constant-field coset index. For each character term use the finite-monodromy sheaf with that trace. The compactly supported Euler characteristic on the punctured line costs a constant times the rank (even when \(m\) grows), by tameness. If any symmetric-power trace degree \(k_i>0\), there are no geometric invariants, because the detector kernel still has Zariski-dense projection onto the connected product and one of the symmetric-power factors is nontrivial. The total error in a weighted moment is therefore \(O_r(\sqrt{p|A|}\prod_i(k_i+1))\).

For the unweighted chart size, the main Frobenius trace on geometric invariants is the average of \(1_A\) on \(C\), given by averaging the finite character over the normal subgroup \(H\), so it is \(\rho\). The error is \(O_r(\sqrt{p|A|})\), with relative size \(O_r(\eta)\). On dividing the weighted errors by the chart size the old Chebyshev-to-box argument gives \(O_r(1/K+\eta K^r)\) and hence the asserted rate. In the worst nonempty case \(\rho\ge1/|H|\), so \(\eta\le |H|/\sqrt p\); this is the origin of the uniform \(1/(6r)\) depth threshold.
