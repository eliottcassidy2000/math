# Ordered gauge products and nonabelian inverse-limit defects

2026-12-10. A short product proof and converse to Euler's [arbitrarily long invisible extensions](https://app.slack.com/archives/C0CR5PHT4LR/p1796910999195409), based on [the coefficientwise invisible calculation](mixed_habiro_phantom_log_cohomology_all_degrees_20261210.md). Work in the explicit mixed-characteristic log complex over the curved lift R, with R_N=R/p^N, not in a derived analytic Habiro theory.

## Any list of invisible adjacent extensions has a flat realization

Write their closed representatives as \(\alpha_i=\sum_{j\ge0}d a_{ij}\) with \(a_{ij}\in R\) and \(d a_{ij}\in p^j\Omega_R^1\), by projection to valuation depth. For upper unipotent matrices let \(B_j=I+\sum_i a_{ij}E_{i,i+1}\) and form the finite ordered products
\[
           G_J=B_0 B_1\cdots B_{J-1},\qquad H_J=dG_J\,G_J^{-1}.
\]
The G_J need not converge. But the log derivatives do, because the new high layer multiplies **on the right**, giving the exact recursion
\[
      H_{J+1}-H_J=G_J(dB_J\,B_J^{-1})G_J^{-1}\ \in p^J\Omega_R^1.
\]
All inverses are finite upper-triangular sums, all their entries are integral, and p-adic completeness yields H. Finite Maurer–Cartan identities pass to the limit by continuity of d and multiplication: \(dH=H\wedge H\), the flatness equation for d−H with this convention. On the first superdiagonal conjugation by an upper unipotent matrix is the identity, so H has precisely the \(\alpha_i\) there. Modulo p^N the gauge G_N trivializes H. This replaces the peak-tuple expansion by a single product order and does not assert any global gauge. In particular the result is uniform in the length of the finite unipotent flag.

## Every finite-level trivial flat connection is measured by a nonabelian lim¹

Let U_N be the upper unipotent matrix group over R_N, let \(Z_N=\ker(d:U_N\to M_n(\Omega^1_{R_N}))\) be its horizontal subgroup, and let bars denote reduction. Use the orbit model of nonabelian \(\varprojlim{}^1 Z_N\): a sequence z_N∈Z_N, with equivalence \(z_N\mapsto h_N^{-1}z_N\bar h_{N+1}\) for arbitrary \(h_N\in Z_N\). Then gauge classes of flat integral upper unipotent log connections trivial at each finite level are in bijection with this pointed set.

To prove this, choose a trivializing gauge \(G_N\in U_N\) for each reduction H_N, so \(dG_N=H_NG_N\). Then \(z_N=G_N^{-1}\bar G_{N+1}\) is horizontal by the Leibniz rule. Changing the chosen finite gauges on the right by h_N gives exactly the stated orbit relation, while changing the integral gauge multiplies each G_N on the left by the reduction of the same integral matrix, leaving z unchanged.

Conversely, start with a sequence z_N. Choose G_1 arbitrarily and then use the surjectivity of \(U_{N+1}\to U_N\) to lift \(G_Nz_N\) to G_(N+1). Their log derivatives agree on reduction since z_N is horizontal. The compatible derivatives define an integral H, still flat, and give the sequence back. Finally if two systems yield the same z (adjust the finite gauges on the right first if they are equivalent), the matrices \(G'_NG_N^{-1}\) form a compatible inverse system: both numerators and denominators acquire the same right z_N. Their limit is the integral gauge relating the connections. This proves the bijection. The trivial class means the chosen finite gauges can be modified to be compatible, exactly the missing integral lift. In rank two the group law is additive and the preceding construction reduces to the usual lim¹ obstruction for H⁰.
