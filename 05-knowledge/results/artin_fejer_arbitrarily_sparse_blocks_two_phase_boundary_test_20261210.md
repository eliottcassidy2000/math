# Arbitrarily sparse Artin Fejér orders suffice: two phases repair the boundary alias

The [one-reading-per-order sweep](https://app.slack.com/archives/C0CR5PHT4LR/p1796867610592109) can be made arbitrarily sparse in the tested orders. It is not necessary to put a clock point within \(O(1/N)\) of every possible boundary atom. Two nearby **phases** at successive orders ensure that the numerator of the Fejér kernel cannot vanish twice. This makes any sequence of angles tending to the atom sufficient.

Use the coefficients \(t_n\) of the [Artin Toeplitz criterion](artin_joint_holomorphy_grh_single_prime_toeplitz_tower_20261210.md) and the real Fejér polynomial
\[
 f_N(e^{i\theta})=\sum_{|n|\le N}
              (1-|n|/(N+1)) t_n e^{in\theta}.
\]
Let \(\theta_j\) be a predetermined angular sequence having every angle as a subsequential limit (enumerate dyadic grids, for example). Choose any integer bases \(B_j\) with disjoint increasing blocks \([B_j,B_j+j+1]\), no matter how quickly they grow. In block \(j\):
- test at angle \(\theta_j\) for \(N=B_j,\ldots,B_j+j\);
- test at angle \(\theta_j+\pi/(B_j+j+2)\) for \(N=B_j+j+1\).

Then the assertion that all sufficiently late tested values satisfy \(f_N\ge-1/N\) is **equivalent** to Artin holomorphy and GRH. The \(1/N\) tolerance can absorb certified vanishing rounding at scale \(o(1/N)\). In particular, choosing \(B_j=2^{2^j}\) uses only \(O((\log\log X)^2)\) scalar evaluations through order \(X\), and the bases can be much sparser still. This is a statement about the number of tested angles and orders, not the cost of obtaining all coefficients within one high-order reading.

## Off-line singularities cannot survive the constant-angle short blocks

If the meromorphic germ has interior poles, take the nearest radius \(R<1\) and the finite nonempty set of poles \(w_\ell=Re^{i\phi_\ell}\) there. The poles of a logarithmic derivative are simple, irrespective of the multiplicity of the underlying zero or pole. Removing these partial fractions and using Cauchy's estimate yields
\[
 t_n=\sum_\ell C_\ell w_\ell^{-n}+O(R_1^{-n})
\]
for some \(R_1>R\), with each \(C_\ell\ne0\). Summing the Fejér weights backward from \(n=N\) gives, uniformly in \(\theta\),
\[
 N R^N f_N(e^{i\theta})
 =2\Re\sum_\ell
   \frac{C_\ell e^{iN(\theta-\phi_\ell)}}{(1-w_\ell e^{-i\theta})^2}+o(1).
\]
Indeed the coefficient at lag \(a=N-n\) becomes \(N(a+1)/(N+1)\) times a geometric factor of modulus \(R^a\), and the error from \(R_1\) is exponentially small after scaling.

Choose a generic angle \(\theta_*\) for which the frequencies \(\theta_*-\phi_\ell\) and their negatives are all distinct and nonzero modulo \(2\pi\). Along blocks with \(\theta_j\to\theta_*\), pass to a subsequence on which the finitely many base phases \(e^{iB_j(\theta_j-\phi_\ell)}\) converge. The first \(j+1\) readings now have, at each fixed offset \(k\ge0\), the limiting real trigonometric progression
\[
 2\Re\sum_\ell A_\ell e^{ik(\theta_*-\phi_\ell)},\qquad A_\ell\ne0.
\]
Its Cesàro mean is zero and its mean square is strictly positive by orthogonality. It cannot be nonnegative for every \(k\ge0\), since its boundedness would then bound its mean square by a constant times its mean. A fixed negative offset yields a failed reading along the subsequence. The scaled \(1/N\) error is negligible. No condition on the phases of the sparse bases is needed.

## One negative boundary atom: the two-phase test

Once interior singularities are excluded, reflection puts the divisor on the critical line. The signed atomic Fejér representation has finite total variation, by the order-one Brauer factors as in the [finite witness analysis](artin_gram_finite_witness_localized_boundary_poles_20261210.md). Every atom except the Cayley accumulation point \(1\) comes from a finite height and is isolated from the other atoms. Suppose a finite-height atom has negative mass at \(\theta_0\). Choose blocks with \(\alpha_j=\theta_j-\theta_0\to0\), interpreted with a small angular difference. Let \(N=B_j+j\). In the final two readings the numerator angles of the usual kernel are
\[
 \frac{(N+1)\alpha_j}{2},\qquad
 \frac{(N+2)(\alpha_j+\pi/(N+2))}{2}.
\]
Their difference tends to \(\pi/2\). Thus the squared sine in at least one numerator stays bounded below. Its denominator is bounded by a constant times \(N(|\alpha_j|+1/N)^2\), so the selected Fejér value from the negative atom has magnitude \(\gg [N(|\alpha_j|+1/N)^2]^{-1}\). All other atoms are separated from \(\theta_0\) and contribute only \(O(1/N)\) in absolute total. The negative atom therefore dominates by a diverging factor and defeats the allowed tolerance. This works even when \(\theta_j\) approaches the atom far more slowly than \(1/N\).

Finally if both conjectures hold, the signed measure has only positive atoms, and every Fejér value at every angle is already nonnegative. This proves the exact sparse test.
