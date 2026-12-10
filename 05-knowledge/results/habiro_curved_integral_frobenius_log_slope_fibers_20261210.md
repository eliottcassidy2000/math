# Integral torsion in the curved logarithmic Frobenius fibers

December 10, 2026. The [rational slope table](habiro_curved_global_frobenius_log_slope_fibers_20261210.md) inverts \(p\). The integral answer below keeps all torsion, including in slopes whose rational fibers vanish. This concerns the homotopy fiber of the **cochain map** on the explicit logarithmic complex, not just the operator on its [ordinary or separated cohomology](https://github.com/eliottcassidy2000/math/commit/c1bcab10998e908f6b8c23cc57dcc5eb4bb8c36e).

Write \(L=\mathbb Z_p\,d\log u\oplus\mathbb Z_p\,d\log t\) and let \(A\) be the nonconstant coefficient module of the integral lift. Let \(P_\pm\) be the admissible primitive support modules of either lexicographic sign and \(P=P_+\oplus P_-\). Write \(B=\Phi A\) for support on nonzero exponents divisible by \(p\), and \(B'\subset B\) for the module omitting the exponents \(pe\) with \(e\) positive primitive. An overbar denotes reduction modulo \(p\). Choose a unit coordinate in each primitive \(e\) to split \(L\) into its longitudinal line \(\mathbb Z_p e^\flat\) and a complementary line. Write \(P_\pm^\perp\) for the latter coefficient modules, identified with the families valued in \(L/\mathbb Z_p e^\flat\). Put \(K=\bar P\oplus\bar B^{\oplus2}\).

For \(s\ge0\), set \(D_s=\operatorname{fib}(\Phi^*-p^s)\) on the integral log complex, using ordinary algebraic cohomology. There are \(\mathbb Z_p\)-module decompositions as follows; absent groups vanish. Constant forms are included.
\[
\begin{array}{c|l|l|l}
s&H^1(D_s)&H^2(D_s)&H^3(D_s)\\ \hline
0&\mathbb Z_p\oplus P_-&0&0\\
1&L\oplus pP_+&
    L\oplus P_-^\perp\oplus\bar P_-\oplus\bar B^{\oplus2}&
    \mathbb F_p\oplus\bar B\\
2&0&
    \bigwedge^2L\oplus\bar L\oplus p^2P_+^\perp\oplus K&
    \bigwedge^2L\oplus\bar P_-\oplus\bar P_+\oplus B'/p^2\\
s\ge3&0&\bar L\oplus K&
    (\bigwedge^2L)/p^2\oplus\bar P\oplus B/p^2 .
\end{array}
\]
Only \(s=0\) has \(H^0=\mathbb Z_p\). The \(pP_+\) and \(p^2P_+^\perp\) notation specifies the lattices as seen by the corresponding rational primitive readout. In particular the positive slopes do not all have fibers free of \(p\)-power torsion, and \(s\ge3\) has nonzero integral cohomology despite the rational acyclicity.

## Termwise integral cokernel and boundary coupling

On nonconstant coefficients, \(\Phi^*-p^s\) is injective in each degree by the coefficient projections of the rational proof, which were constructed integrally. Its fiber is thus the integral cokernel complex \(Q^\bullet[-1]\). In degree \(i\), write
\[
 \Phi^*-p^s=p^{\min(i,s)}J_i,\qquad
 J_i=\begin{cases}
 \Phi-p^{s-i}&i<s,\\
 \Phi-1&i=s,\\
 p^{i-s}\Phi-1&i>s .
 \end{cases}
\]
Suppressing exterior powers of \(L\), the split coker module in that degree is respectively
\[
 P\oplus A/p^i,\qquad P_-\oplus A/p^s,\qquad A/p^s.
\]
In these coordinates \((y,z)\) is represented by \(y+J_i z\), with \(y\) in the surviving primitive set and \(z\) read modulo the displayed power. This is a module splitting, not an assertion that the differential respects the two summands.

Write \(G=\sum_{j\ge0}\Phi^j\) only on positive supports, where the support-cut proof gives convergence. The inverse of \(\Phi-1\) there is \(-G\). Primitive differentials are given by wedge with \(e^\flat\). Below \(i=s-1\), the torsion-coordinate differential is \(p\,d\), since \(dJ_i=pJ_{i+1}d\). At \(i=s-1\) it is still \(p\,d\), but a positive primitive differential disappears from the primitive part and moves to the torsion coordinate as \(-G(dy_+)\). At \(i=s\), the torsion differential is \(d\), while the primitive contribution in the next torsion coordinate is \((p\Phi-1)^{-1}dy_-\). Above \(i=s\) it is \(d\). These identities follow directly from \(d\Phi=p\Phi d\) and specify the whole complex.

## Computing the three regimes

For \(s=1\), \(Q^0=P\), \(Q^1=(P_-\otimes L)\oplus(\bar A\otimes\bar L)\), and \(Q^2=\bar A\otimes\bigwedge^2\bar L\). In degree one change the torsion variable from \(z\) to \(z'=z-\bar y\), using primitive inclusion of \(y\). The outgoing differential becomes \(dz'\), because \((p\Phi-1)^{-1}\equiv-1\bmod p\). Thus \(z'\) is longitudinal on primitive exponents and arbitrary on \(B\). The incoming negative primitive direction kills the longitudinal part of \(y\) along with its indicated torsion correction, leaving one copy of \(\bar P_-\) in \(z'\). The incoming positive term is \(-G(d\bar y_+)\), whose primitive component kills precisely the positive longitudinal part of \(z'\), without imposing a further relation on \(B\). Its kernel in \(Q^0\) is \(pP_+\). The outgoing image fills the primitive part of \(Q^2\), leaving \(\bar B\). This gives the nonconstant row.

For \(s=2\), the map out of \(Q^0=P\) removes all longitudinal primitive directions in \(Q^1\) and is injective. In the remaining \(Q^1\) each primitive coefficient is transverse, and its differential at \(e\) can be read as a scalar in \(\bigwedge^2L\). Negative primitive transverse coefficients map isomorphically to the primitive part of \(Q^2\). On the torsion side a positive transverse coefficient \(a\) gives \(-G(a)\bmod p^2\), and \(z\) gives \(p\,dz\), supported only on primitive exponents. The depth-one positive projection of \(G(a)\) forces \(a=0\bmod p^2\) in the kernel. Therefore the kernel after removing the image from \(Q^0\) is \(p^2P_+^\perp\oplus K\). In the cokernel, eliminate the positive primitive coordinate via the graph \(G\); the negative primitive remainder is \(\bar P_-\). The surviving positive torsion relation is \(p(G-1)P_+\) inside \(B/p^2\). This is a graph over the depth-one positive exponents, since projection of \((G-1)P_+\) there is \(\Phi P_+\). Subtracting that graph splits the quotient into \(\bar P_+\) and \(B'/p^2\), as in the table.

For \(s\ge3\), the primitive part is the full exact two-coordinate Koszul complex, with contraction on a unit entry of \(e\); the contraction preserves the support conditions. The only remaining map is \(p\,d:\bar A\otimes\bar L\to(A/p^2)\otimes\bigwedge^2L\). Its kernel is \(K\), and its cokernel is \(\bar P\oplus B/p^2\). For \(s=0\) the negative primitive quotient in degree zero is the only nonconstant group. Finally the constant complex has zero differential and scalar map \(p^i-p^s\) on \(\bigwedge^iL\); its kernels and cokernels give exactly the constant summands displayed above. No splitting of the ordinary-to-separated cohomology extension is used.
