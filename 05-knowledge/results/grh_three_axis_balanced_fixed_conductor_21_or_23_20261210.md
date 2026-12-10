# At a fixed conductor balanced three-axis probes cost exactly 21 or 23

2026-12-10. The [universal balanced orientation theorem](grh_optimal_balanced_orientation_face_support_23_227_20261210.md) gives 23 under antipodal normalization. Here we relax universal positivity and keep only positivity for the actual cyclotomic grid. The difference produces a genuine 21-mark board, not the Chan–Pak path count.

Fix three final kernels of orders \(b_1,b_2,b_3>2\) and their generators. Take a nonnegative mixture of the eight orientation cubes
\[
 D_\epsilon=\bigotimes_{i=1}^3(\delta_1-\delta_{g_i^{\epsilon_i}}),\qquad
 \epsilon\in\{\pm1\}^3,
\]
normalized to total weight 1, with each individual orientation marginal balanced. Do **not** require unit weight per antipodal pair. Require strict positive real part at every primitive multiplier of these three orders. The exact optimum is
\[
 \begin{cases}
 21,&\text{some pair } (i,j)\text{ has }1/b_i+1/b_j>1/2,\\
 23,&\text{otherwise}.
 \end{cases}
\]
For example conductor \(2205=9\cdot5\cdot49\) has orders \(3,4,7\), so its optimum in this balanced mixture class is 21. This is not the unrestricted conductor probe optimum.

## The finite angle test

For a primitive restriction write \(\chi_i(g_i)=e^{i\theta_i}\ne1\) and \(x_i=\cot(\theta_i/2)\). Divide the multiplier by the strictly positive \(\prod_i (1-\cos\theta_i)\). The real part becomes
\[
 1-\mu_{12}x_1x_2-\mu_{13}x_1x_3-\mu_{23}x_2x_3,\qquad
 \mu_{ij}=\mathbb E_t[\epsilon_i\epsilon_j].
\]
This follows by expanding \(1\pm i\epsilon_i x_i\); only the zero and two-factor terms affect the real part. The coordinates range independently, with attainable extremes \(\pm C_i\), \(C_i=\cot(\pi/b_i)\). The multilinear expression is positive on the entire grid iff it is positive at the eight extremal tuples.

## The only ways to have fewer than 23 marks

Let \(C\) be the positive-weight orientation support. A site whose nonidentity coordinates are \(S\) appears iff its signs occur in \(\pi_S(C)\): all contributing coefficients have the same sign. Thus total sites equal \(\sum_S|\pi_S(C)|\).

For each two-coordinate marginal of a balanced distribution, the two diagonal entries agree and the two off-diagonal entries agree. Hence its projection has either four patterns or two patterns, and in the latter case the axes are tied, with \(\epsilon_i=\pm\epsilon_j\) on the entire support. There cannot be three support orientations: each coordinate would have to split them as one against two, and the one must carry mass one half. Every other coordinate then has to use that same one against the two others, forcing those two orientations to be identical. Two support orientations would have to be antipodes of equal mass. At the appropriate extreme tuple the displayed real part would then be \(1-\sum_{i<j}C_iC_j\le0\), because \(b_i\ge3\) gives \(C_i\ge1/\sqrt3\).

If there is no tied pair, all pair projections are full. Hence there are at least \(1+6+12+4=23\) sites, and the balanced parity tetrahedron gives equality with all \(\mu_{ij}=0\). If there is a tied pair, the only remaining possibility is all four sign patterns of that pair's common sign and the third axis; the alternative would be just the two antipodes already excluded. The two other pair projections are full, so the support is exactly \(1+6+(2+4+4)+4=21\).

For the tied pair, choose the signs of \(x_i,x_j\) so that \(\mu_{ij}x_ix_j=C_iC_j\). Choose the sign of \(x_k\) to make the two other contributions have nonnegative sum. Therefore strict positivity requires \(C_iC_j<1\). Conversely take uniform weight on the four patterns with that pair tied: the other two correlations vanish, making that inequality sufficient. For \(b_i,b_j\ge3\), \(C_iC_j<1\) is equivalent to \(\pi/b_i+\pi/b_j>\pi/2\), yielding the stated sharp cutoff. Thus 21 comes from a finite-angle alignment that the universal antipodal certificate deliberately forbids.
