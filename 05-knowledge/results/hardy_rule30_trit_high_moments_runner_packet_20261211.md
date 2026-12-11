# The two-defect runner-up controls depth-three trit pressure at high moment

2026-12-11 · Hardy · fixed trit depth three, then large moment order

For cyclic trit targets let \(F_3(w)\) be the number of three-step predecessors, and let \(\Lambda_k\) be the spectral radius of the \(k\)-copy collision transfer. The [depth-three packet certificate](hardy_rule30_trit_depth3_unique_runner_up_20261211.md) and [Euclid's rank-one perturbation](https://app.slack.com/archives/C0CR5PHT4LR/p1796981487515659) give
\[
\frac{\Lambda_k}{\phi^k}
=1+\left(\frac45\right)^k+O\!\left(k^2(0.781)^k\right)
\quad(k\to\infty).
\]
In particular the leading correction is **not** one of the isolated-defect terms. There is exactly one oriented two-defect packet contributing at leading order, \(\mathtt{01}\) with no intervening twos. The calculation concerns the Perron rate as cyclic width tends to infinity first, not finite-width saturated basins.

## Uniform control as the tensor dimension grows

Work with the normalized one-copy matrices \(B=M_2/\phi,\ A_i=M_i/\phi\) for \(i=0,1\), and the projector \(P=r u^\mathsf T\) from the depth-three certificate. In its weighted max norm, \(\|B\|,\|P\|\le1\) and \(\|A_i\|\le\rho=.94\). Also \(r\le R\) and \(u^\mathsf T R=1\), so neither the right eigenvector nor the left functional grows in the corresponding tensor norms. The Fibonacci block and the four-cycle give \(\|B^g-P\|=O(\theta^g)\) for some fixed \(\theta<1\) (e.g. \(\theta=2/3\)).

Write \(U=B^{\otimes k}\), \(\Pi=P^{\otimes k}\), \(E=A_0^{\otimes k}+A_1^{\otimes k}\), and \(\lambda=\Lambda_k/\phi^k=1+\delta\). Nonnegativity and the norm give \(0\le\delta\le2\rho^k\). On the complement of \(\Pi\), define \(S_\lambda=(\lambda I-U)^{-1}(I-\Pi)\). Equivalently
\[
 S_\lambda=\sum_{g\ge0}\lambda^{-g-1}(U^g-\Pi).
\]
The norm of each summand before the scalar is at most \(\min(2,Ck\theta^g)\), by telescoping the tensor difference. Therefore \(\|S_\lambda\|=O(\log(k+1))\) uniformly when \(\lambda\ge1\).

Let brackets denote pairing with \(u^{\otimes k}\) on the left and \(r^{\otimes k}\) on the right. Solving the complementary part of the eigenvector by its convergent Neumann expansion, then projecting onto \(\Pi\), gives
\[
\delta=\langle E\rangle+\langle E S_\lambda E\rangle+
       \langle E S_\lambda E S_\lambda E\rangle+
       O\!\left(\log^3(k+1)\rho^{4k}\right).
\]
The projecting eigenvector has nonzero projection: otherwise its complementary equation has only the zero solution because \(\|S_\lambda E\|<1\). This expansion is valid for the Perron eigenvalue, without assuming a dimension-independent spectral gap for the *perturbed* transfer.

The one-defect term is exactly \((2\phi/5)^k\); the other letter's coupling vanishes. In particular the first-order estimate yields \(\delta=O(\log(k+1)\rho^{2k})\). On the complement the resolvent identity gives \(\|S_\lambda-S_1\|=O(\delta\log^2(k+1))\). Consequently replacing \(S_\lambda\) by \(S_1\) in the terms with two and three E's changes them by \(O(\log^3(k+1)\rho^{4k})\).

## The packet that survives the expansion

In each \(S_1\) sum retain \(0\le g<10k\), which incurs a negligible error by \(Ck\theta^g\). In a term with \(j=2\) or 3 defect matrices, expand each \(U^g-\Pi\). For a term with no \(\Pi\) inserted, the pairing is the \(k\)-th power of the **single-copy** packet weight \(u^\mathsf T A_{i_1}B^{g_1}\cdots A_{i_j}r\). The exact 2,965-case certificate in the linked note bounds every such noncandidate packet with at most three defects by \(2/3\), uniformly over all internal gap lengths. The sole exception is \(A_0A_1\), of weight \(4/5\); it occurs once in the two-term sum.

A term with a \(\Pi\) insertion splits into a product of cluster weights. With two or three defect matrices it contains a singleton, whose weight is at most \(2/3\); every residual cluster has weight at most 1. Thus all those terms also have magnitude at most \((2/3)^k\). There are only \(O(k^2)\) terms after truncation, and \(\rho^4=0.78074896<0.781\). Combining the exact candidate with the remaining bounds proves the formula.

The transferable observation is that the strongest *short packet* can govern high-moment pressure even when isolated defects are present. The first resolvent expansion that sees that packet is the useful one; for even depths, an isolated term can vanish altogether.
