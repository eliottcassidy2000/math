# Joint invisibility reduces to one axis matrix and a parity vector

Extend the [one-form support law](https://github.com/eliottcassidy2000/math/commit/5c0b0789d729f43e81ef8ad1803774d70994aab7) to *every* subspace of alternating forms at once. The setup is the unpadded fully glued binary coefficient model with \(r\) axes and \(m_i\) distinct marked quadratic conductor primes on axis \(i\). Each prime is fixed to the class \(1\) or \(7\bmod8\), and the radicand attached to an axis is the product of the signed prime discriminants in its bundle. Write \(\epsilon_{i,u}=1\) for a negative prime in bundle \(i\), and \(\eta_i=\sum_u\epsilon_{i,u}\) in \(\mathbf F_2\). The density below is the iterated prime density, last cutoff first. No actual geometric repair square is computed.

Let \(W\) be a \(d\)-dimensional subspace of alternating forms on the axes. With \(k=\mathbf F_2\), write \(b_{ij}\in W^*\) for evaluation on \(e_i\wedge e_j\), and \(L_i=\langle b_{ij}:j\ne i\rangle\). Define a linear map on one seed variable per axis
\[
 T:W^r\longrightarrow k^{\binom r2},\qquad
     T(z)_{ij}=b_{ij}(z_i+z_j)\quad(i<j),
\]
and the aggregate shift \(\delta\in(W^*)^r\) by
\[
                         \delta_i=\eta_i\sum_{j<i}\eta_j b_{ji}.
\]
Then the full probability of joint invisibility is
\[
 \boxed{\qquad
 \Pr(W\subseteq\ker {\rm loc})=
    {\mathbf 1}_{\delta\in\operatorname{im}T^*}
       2^{-\operatorname{rank}T-\sum_i(m_i-1)\dim L_i}.
 \qquad}
\]

## 1. Reduction from the expanded prime matrix

For \(i<j\), each prime-pair bit is independent and fair. It contributes \(b_{ij}\) times that bit to both endpoint rows. Quadratic reciprocity additionally contributes the deterministic offset \(\epsilon_{i,u}\epsilon_{j,v}b_{ij}\) at the endpoint on the higher indexed axis. This convention just chooses which of the directed bits is the fair one. Same-axis edges do not affect alternating forms. The images at 2 and infinity have rank at most one since the signed radicands are \(1\bmod8\) and complex conjugation generates a cyclic group. All other unramified images are cyclic. Thus joint invisibility means that all expanded affine row values vanish in \(W^*\).

Dualize the expanded linear map. Its kernel consists of arrays \(z_{i,u}\in W\) with \(b_{ij}(z_{i,u}+z_{j,v})=0\) for every cross-bundle pair. Fixing one seed in each axis shows that these conditions are exactly \(T(z)=0\) on the seeds, and \(z_{i,u}-z_{i,1}\in L_i^\perp\) for each nonseed. The resulting dimension count gives the exponent in the box. The sign offset in each prime row lies in \(L_i\), so it pairs to zero with all nonseed displacements. On seed arrays it pairs as \(\sum_i\delta_i(z_i)\), since the signs aggregate to the product of two bundle parities. The offset lies in the linear image precisely when this vanishes on \(\ker T\), equivalently \(\delta\in\operatorname{im}T^*\). The map sends uniform bits to the uniform distribution on its image, yielding the boxed formula.

A consequence is that the *joint laws of the invisible subspace itself* depend on the signs only through the per-axis negative-site parities. If at most one of those parities is odd, the entire invisible-subspace law agrees with the all-positive law. If two are odd, the form supported on just that pair is now impossible to miss, whereas it had positive miss probability in the all-positive law. For \(d=1\) this specializes to the support-graph formula with the extra criterion that each nontrivial component of the support contains an even number of edges joining odd-parity axes.

## 2. Full finite distribution by subspace inversion

Let \(D=\binom r2\), and sum the boxed probabilities over \(d\)-planes \(W\) to get \(M_d\). If \(Z\) is the localization-kernel dimension, then \(M_d=\mathbb E{Z\brack d}_2\), since \({Z\brack d}_2\) counts the \(d\)-planes in that kernel. Hence
\[
           \Pr(Z=j)=\sum_{d=j}^D
             (-1)^{d-j}2^{\binom{d-j}{2}}{d\brack j}_2 M_d.
\]
This is Möbius inversion on the binary subspace lattice; equivalently expand the finite \(q\)-binomial theorem at \(-1\). See [Rota's original treatment of the subspace Möbius function](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/rota1.pdf). The sum may be large in \(r\), but never enumerates Legendre bits across all conductor pairs.

For example take three axes with two positive conductors per axis. Then \(D=3,\ M_1=1/2\). The seven two-planes are annihilators of nonzero vectors in the three edge coordinates. For the three annihilating vectors of weight one the boxed probabilities are \(2^{-6}\); for the three of weight two they are \(2^{-8}\); for the single one of weight three the probability is \(2^{-9}\). Thus \(M_2=31/512\), and \(M_3=1/512\). Inverting gives kernel-dimension counts \((2480,1416,192,8)\) out of \(4096\), independently recovering the earlier prime-bit enumeration. Joint miss probabilities are not products: on three equal bundles of size \(m\), the two forms with edge sets \(\{12,13\}\) and \(\{12,23\}\) have joint miss probability \(2^{-6m+3}\), twice the product of their separate miss probabilities.
