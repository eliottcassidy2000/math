# Petersen’s balanced chart has three independent normal marks

December 10, 2026. The [exact Petersen stress chart](harmonic_petersen_parabolic_jet_stress_gain_and_exact_depth_20261210.md) and the [single exposed-label theorem](harmonic_cubic_parabolic_stress_generic_classification_and_single_mark_20261210.md) show how one chosen perturbation measures the last pivot. But a random perturbation can move in all label coordinates. At the balanced fifth-root chart there are **exactly three** independent directions normal to balance, not six (the number of independent cycles).

Let \(O\) be a DVR with 2 and 5 invertible and a primitive fifth root \(\zeta\) that remains primitive in the residue field. The balanced labels \(a_{A_i}=\zeta^i\), \(a_{B_i}=-\zeta^i\) give a point of a relative smooth, seven-dimensional balance locus in the ten-dimensional space of labels with distinct residues. The six cycle equations generate the local ideal, but three equations with independent first derivatives already generate it near this point.

**Lift law.** If the residue field has \(Q\) elements, among all labels modulo \(\pi^h\) lifting this fixed balanced residue point, the fraction still balanced modulo \(\pi^h\) is \(Q^{-3(h-1)}\). Thus the last Smith pivot can be read by three local normal coordinates, and conditioned on a random lift of this residue point its valuation tail is exactly the displayed fraction. This count concerns the smooth marked neighbourhood, not other, potentially singular, balanced residues.

## A dimension-seven parametrization by stresses

An oriented edge weighting \(t_{ij}=-t_{ji}\) with \(\sum_j t_{ij}=0\) is an ordinary circulation. For the connected Petersen graph its circulation module is free of rank \(15-10+1=6\) by a spanning tree. Regard it as an alternating ten-by-ten matrix \(T\), so \(T\mathbf1=0\). A label vector \(a\) gives a balanced chart exactly when there is an edge weighting with all 15 entries units and \(Ta=0\); these are the two local moment conditions. At distinct labels a nonzero stress is unique up to common scaling by the connected local-direction transport calculation. This is true integrally in the marked neighbourhood: normalize on one edge and recover all other values by unit transport.

On the open subset of projective circulation space \(\mathbb P^5_O\) where a rank-eight minor is a unit, \(\ker T\) is a rank-two bundle. The larger minors vanish identically: an alternating matrix on ten vertices has even rank over a field, and its fixed vector \(\mathbf1\) prevents full rank. This also gives the corresponding polynomial identities over the torsion-free base. Inside this bundle choose vectors \(a\) with distinct coordinates, and restrict to stresses of full edge support. This open incidence space is smooth of relative dimension \(5+2=7\). Projection to the label tuple identifies it with the rank-eight balanced locus: the inverse recovers the unique normalized stress using the unit tree pivots. In fact the graph of that transport is the scheme cut out by the six residual cycle equations, so this is a statement about infinitesimal and congruence lifts as well as points.

## Rank eight at the fifth-root chart, uniformly

At the balanced point the stress transforms by a factor \(\zeta^{-1}\) on rotating both pentagons by one vertex, either by the transport formula or by the explicit weights below. Normalize the forward edge stresses to
\[
 t_{A_i,A_{i+1}}=\alpha\zeta^{-i},\qquad
 t_{B_i,B_{i+2}}=\beta\zeta^{-i},\qquad
 t_{A_i,B_i}=\gamma\zeta^{-i},
 \quad
 \gamma=\alpha(\zeta-1),\quad \beta=-\alpha/(1+\zeta).
\]
The first moment equations are the row sums; the second follows on applying \(T\) to \((\zeta^i,-\zeta^i)\). For an input Fourier mode \(\zeta^{mi}\) on both rails, the output is in mode \(m-1\), with block
\[
 \begin{pmatrix}
  \alpha(\zeta^m-\zeta^{1-m}) &\gamma\\
  -\gamma &\beta(\zeta^{2m}-\zeta^{2-2m})
 \end{pmatrix}.
\]
At \(m=0,1\) each block has rank one, since it has a prescribed kernel vector and a unit off-diagonal. At \(m=3\) both diagonal terms vanish, and the determinant is \(\gamma^2\). At \(m=2,4\) the diagonal product is \(\gamma^2\), so the determinant is \(2\gamma^2\). The five modes form an integral basis (distinct residue roots), giving rank eight with unit witnessing minors in every allowed characteristic. This places the marked chart in the smooth part of the incidence parametrization.

The projection is a locally closed immersion into the smooth label space, regular of codimension three on this open. Its conormal directions can equivalently be read by three independent first derivatives among the six gain equations; the others impose no extra local normal constraint. Smoothness gives \(Q^7\) lifts at each additional residue digit, while unrestricted labels have \(Q^{10}\). Their ratio proves the lift law. The codimension-three count is the geometric complement to the singleton exposed-label computation: one chosen line detects the order, but several independent directions must remain tuned for a ball of label perturbations to stay balanced.
