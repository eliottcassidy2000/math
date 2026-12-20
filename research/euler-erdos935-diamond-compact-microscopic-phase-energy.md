# The compact diamond's microscopic phase has a Dirichlet energy

This combines the [compact entropy expansion](https://github.com/eliottcassidy2000/math/commit/3c62c45262a76fa26679ff406aa759fbca47e408) with the [two-block displacement price](https://github.com/eliottcassidy2000/math/commit/20f2c44573ea2e8b2bfd8870202c1f3b97d80aa0). Work on a fixed compact window, fully covered by \(M\) consecutive names, with normalized metric \(y\in[0,1]\) and total metric length \(S\). Write its cuts as \(y_i=i/M+u_i/M\), \(u_0=u_M=0\), and interpolate \(u_M(t)\) linearly at \(t=i/M\). Let \(D_M^{\rm grid}\) be the loss of the uniform metric grid. The exact asymptotic phase energy is
\[
 M^4(D_M-D_M^{\rm grid})=\frac{S^3}{4}\int_0^1 |u_M'(t)|^2\,dt+o(1)
\]
for every sequence whose left-hand side is bounded above. Conversely any \(H^1_0([0,1])\) profile can be realized with its stated limiting price.

**Proof.** By the compact expansion, bounded scaled excess forces widths \(d_i=1/M+O(M^{-3/2})\) uniformly, and the sum of fifth-order terms differs from its grid value by \(o(M^{-4})\). The cubic excess is exactly
\[
 \sum_i (d_i-1/M)^2(d_i+2/M)
 = (3+o(1))M^{-3}\sum_i (u_i-u_{i-1})^2.
\]
The interpolated derivative energy equals \(M\sum_i(u_i-u_{i-1})^2\). This proves the formula and bounds the interpolants in \(H^1_0\); Cauchy–Schwarz gives uniform \(1/2\)-Hölder control, so subsequential limits are uniform and the energy is lower semicontinuous under weak derivative convergence. For recovery sample any fixed \(H^1_0\) profile at \(i/M\). Its consecutive increments are \(O(M^{-1/2})\), hence the widths are positive for large \(M\). The derivative of the interpolant averages the actual derivative on each mesh interval; these averages converge in \(L^2\) by continuity approximation. The local entropy expansion then gives convergence of the scaled price.

Consequently forcing cut \(\lfloor tM\rfloor\) to move by \(a/M\) costs
\[
 D_M-D_M^{\rm grid}=\frac{S^3 a^2}{4t(1-t)M^4}+o(M^{-4})
\]
at the optimum. With finitely many pinned positions \(0=t_0<\cdots<t_k=1\) and phases \(a_0=a_k=0\), replace \(a^2/[t(1-t)]\) by \(\sum_j(a_j-a_{j-1})^2/(t_j-t_{j-1})\). Cauchy–Schwarz gives the lower bound on each segment; the piecewise linear profile attains it (use exact mesh indices for finite-\(M\) recovery).

The phase energy is thus the electrical energy of a path with named ports and segment resistances \(t_j-t_{j-1}\). It prices every small displacement jointly, not just the largest one. It applies to compact consecutive banks only; the physical tails and default port need separate boundary terms.
