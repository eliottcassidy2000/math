# \(S_3\) face masks recover genus, and a cyclic palette reads orientability

In the [surface-seam construction](https://github.com/eliottcassidy2000/math/commit/ce6ce57888c9e4f3bacd1eb3ca162f6982e7fdeb), proper subsets of facial masks are exactly independent. Replace the cyclic palette by the regular action of a finite group \(G\), with independent uniform edge labels. A face passes iff its ordered boundary product is the identity, so each face passes with probability \(1/|G|\). For a connected closed surface \(\Sigma\) with \(m\) faces and Euler characteristic \(\chi\), the multiplicative correction to independent all-pass probability is
\[
 K_\Sigma(G)=|G|^{\chi-1}\#\operatorname{Hom}(\pi_1\Sigma,G).
\]
For \(G=S_3\) this correction is particularly simple:
\[
 K_\Sigma(S_3)=
 \begin{cases}
  2+4^{1-g},&\Sigma\text{ orientable of genus }g,\\
  2+2^{2-h},&\Sigma\text{ nonorientable with }h\ge1\text{ crosscaps}.
 \end{cases}
\]
At a common face count, these observations recover the genus or crosscap count once orientability is known. They also determine orientability with one extra \(C_3\) palette read: its multiplier is 3 on any orientable surface and 1 on a nonorientable surface. \(S_3\) alone does **not** distinguish an orientable genus \(g\ge1\) from the nonorientable crosscap count \(h=2g\); the two corrections agree exactly then.

**Proof of the mask law.** For any omitted face, solve the other facial product equations on the edges of a dual spanning tree from the leaves upwards, exactly as in the spherical case. Each successive equation contains its own pivot once, so arbitrary prescribed face products uniquely determine the pivots given the remaining labels. This proves all proper pass marginals are independent uniforms. For the joint count impose flatness on every face. At a primal spanning tree, assign its vertex transports arbitrarily (\(|G|^{v-1}\) choices if \(v\) is the vertex count). The residual edge labels encode a presentation of the surface group with face relators. Equivalently choose a based homomorphism and restore the tree transports; the correspondence is bijective. Thus all-pass probability is \(|G|^{v-1-e}\#\operatorname{Hom}\), where \(e\) counts edges. Dividing by \(|G|^{-m}\) gives the multiplier. As before, the whole distribution of the pass bits follows by inclusion–exclusion; the only difference from the independent word law is controlled by the top moment.

**Evaluation.** The [Frobenius–Schur and Mednykh surface formulas, in Klug's treatment](https://arxiv.org/abs/2106.11089), give these multipliers as \(\sum_\rho d_\rho^{2-2g}\) and \(\sum_\rho \nu_\rho^h d_\rho^{2-h}\), respectively, where \(d_\rho\) is dimension and \(\nu_\rho\) is the Frobenius–Schur indicator. For \(S_3\) the dimensions are \(1,1,2\), all three realized by real orthogonal representations so all indicators are \(+1\). For \(C_3\), all three characters have dimension one but only the trivial one has nonzero indicator. Equivalently the abelian law uses the single coefficient-two seam on a nonorientable surface, where multiplication by two is invertible modulo three. Reading the two multipliers, first use \(C_3\) to identify orientability, then the strict monotonicity of the relevant \(S_3\) expression to recover \(g\) or \(h\).

For a same-face-count comparison, the torus and Klein bottle have the same \(S_3\) multiplier 3 but separate under \(C_3\), whereas torus and orientable genus two agree under every cyclic palette but separate under \(S_3\) (3 versus \(9/4\)). All proper facial pass subsets remain independent in each comparison. This is a finite local-wheel holonomy read, not a statement about prime adjacency.
