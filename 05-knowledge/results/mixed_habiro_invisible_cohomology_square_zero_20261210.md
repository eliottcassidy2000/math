# The finite-precision invisible ideal is square-zero in mixed curved log cohomology

2026-12-10. [Gauss's Frobenius calculation](https://github.com/eliottcassidy2000/math/commit/f5f538aaed8fc46a0b452cb7488e6e9242d185c9) shows that two Frobenius-fixed invisible H¹ classes have zero cup product. The vanishing holds for **every pair of invisible classes**, regardless of their Frobenius behavior. This is for the explicit mixed-characteristic logarithmic complex.

Use [the full coefficient description](mixed_habiro_phantom_log_cohomology_all_degrees_20261210.md). For a nonzero exponent v=(a,b) put \(d_v=p^{s(v)}\), \(s(v)=\min(v_p(a),v_p(b))\). An invisible 1-class has a closed representative whose v coefficient is \(x_v(v_1,v_2)\), where the formal divided family x is not required to be admissible, but \((d_vx_v)\) is. Constants of an invisible class vanish. Write two such families x and y.

At output exponent w=v+z the coefficient of the wedge product is the convergent coefficient sum of \(\det(v,z)x_v y_z\). For w=0 every term is zero. For w≠0 the exact divisibility estimate is
\[
     \det(v,z)/d_w\ \in\ p^{\max(s(v),s(z))}\mathbb Z_p.
\]
Indeed \(\det(v,z)=\det(v,w)=-\det(z,w)\). The first expression has divisibility \(d_v d_w\), and the second \(d_z d_w\). This is stronger than the sitewise divisibility by \(d_w\) needed at finite precision.

Define the divided product coefficient at w as the sum of \((\det(v,z)/d_w)x_vy_z\). At target precision p^N we may discard **all** summands with \(s(v)\ge N\) or \(s(z)\ge N\). On the remaining exponents both x and y, reduced modulo p^N, have admissible curved support: if their entry is nonzero mod p^N, the corresponding weighted entry d_v x_v or d_z y_z is nonzero mod p^(2N). A subset of its support at precision 2N is therefore admissible.

The usual finite-convolution support proof for the curved ring applies to any coefficientwise weighting of pairs of two admissible supports. For a fixed output only finitely many pairs contribute at precision N: choose a sufficiently small input cut whose pair sums miss the output, leaving a pair with at least one index in the finite exceptional support. For any output cut, the same small-cut argument plus the finitely many translations by the exceptional support shows only finitely many outputs outside it. Thus the divided sums define an admissible family modulo p^N. These sums are compatible for varying N because new excluded pairs have the displayed extra divisibility, and the weights are integral. The inverse limit gives an admissible divided family in R_*.

Multiplying it by d_w recovers the actual wedge coefficient, so the wedge is exact by the degree-two coefficient test. The proof does not choose a formal primitive and multiply it in the ring (such a primitive may not belong to the ring at all); the bound on the determinant is what makes the needed divided convolution legal. Since constants have no invisible part and the complex ends in degree two, the entire ideal of finite-precision invisible classes is square-zero.
