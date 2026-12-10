# Which extra trace bit detects a scalar torsion patch?

December 10, 2026. Following [the scalar-patch calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796903343203069) and [the integral product level](paley_legendre_level32_isolate_puncture_commutators_20261210.md), this determines the exact residual trace law, the optimal bit distinguishing it from Haar, and the error from discarding all subsequent bits. The probability measure here is Haar on a determinant coset, not an assertion that finite-field Frobenius can be replaced by that law at arbitrary depth.

## Nonscalar patches: the remaining digits are exactly fair

Fix odd determinant \(p\) and a matrix \(M_0\bmod 2^m\) with \(M_0\equiv I\bmod2\). In this paragraph assume \(m\ge2\) and the largest scalar depth \(t\) satisfies \(t<m\). Choose a determinant-\(p\) lift, writing its four entries \(A,B,C,D\), and sample its right translate by Haar on \(K_m\). A Haar parameterization of \(K_m\), with \(q=2^m\), is
\[
 \begin{pmatrix}1+qx&qy\\qz&(1+q^2yz)/(1+qx)\end{pmatrix},
\]
with independent Haar \(x,y,z\). Every congruence layer is uniform by counting these three free coordinates. Normalize the trace displacement from the base lift by \(2^{m+t}\). It has the form
\[
  (A-D)2^{-t}x+B2^{-t}z+C2^{-t}y
       + 2^{m-t}D\,\frac{x^2+yz}{1+qx}.
\]
At least one linear coefficient is odd. Holding the other two variables fixed, the map in that variable is an odd multiple plus a constant and a strict 2-adic contraction. It is a bijective isometry (hence Haar-preserving). Thus the forced \(m+t\) digits are **all** the bias: the normalized remainder is exactly Haar when \(t<m\).

## Scalar patches: an exact law and one optimal bit

Suppose \(m\ge2\) and the patch is scalar \(aI\bmod q\), \(q=2^m\), \(a\) odd. Set \(\mu=(p-a^2)/q\in\mathbf Z_2\), and define the normalized residual trace \(s=(\operatorname{tr}M-a-p/a)/q^2\). Write the top-left entry as \(a+q x\) and the two off-diagonals as \(q y,q z\). These coordinates are independent Haar; solving for the last entry gives
\[
 yz=x^2-(\mu/a+qs)x-as .
\]
For a given \(s\) the congruence for \(z\) and the possible valuations of \(y\) show the density modulo \(2^k\) relative to Haar is
\[
 \frac12\sum_{j=0}^{k-1}\Pr_x\bigl(x^2-(\mu/a+qs)x-as\equiv0\bmod2^j\bigr)
 +\Pr_x\bigl(x^2-(\mu/a+qs)x-as\equiv0\bmod2^k\bigr).
\]
Indeed each valuation \(j<k\) has mass \(2^{-j-1}\) and the congruence, if possible, has \(z\)-mass \(2^{j-k}\); \(y=0\bmod2^k\) gives the last term. When \(\mu\) is odd, the equation has two simple roots for even \(s\) and no root for odd \(s\) at every positive depth. The density is exactly \(3/2\) on even \(s\), \(1/2\) on odd \(s\); total variation from Haar is \(1/4\), entirely visible in the first bit.

When \(\mu\) is even, put
\[
 D_s=(\mu/(2a)+qs/2)^2+as .
\]
This polynomial is a bijective 2-adic isometry in \(s\), since its linear part is odd and the variable contribution of the square is even and Lipschitz with constant at most \(1/2\). Completing the square identifies the distribution in that coordinate with the law of \(x^2+yz\). For its density \(w(d)\) against Haar, the explicit table is
\[
\begin{array}{c|c}
 d & w(d)\\ \hline
 0 & 3/2\\
 v_2(d)=2h+1 & 3/2-(3/4)2^{-h}\\
 d=2^{2h} u,\quad u\equiv3\bmod4 & 3/2-(3/4)2^{-h}\\
 d=2^{2h} u,\quad u\equiv5\bmod8 & 3/2-(1/2)2^{-h}\\
 d=2^{2h} u,\quad u\equiv1\bmod8 & 3/2 .
\end{array}
\]
Here \(u\) is odd. For \(j\le v_2(d)\), the square-root congruence has mass \(2^{-\lceil j/2\rceil}\); after an odd valuation it has mass zero. After an even valuation \(2h\) its remaining mass is \(2^{-h}\) times the odd-unit root mass at depth \(j-2h\). Those masses have sum \(1/2,1,2\) for the last three unit types of the table: one root mod 2, two mod 4 when admissible, and four mod \(2^k\) for \(k\ge3\) precisely on the unit square class. Summing the preceding density formula proves the table. The last term vanishes in the limit, and the root mass is bounded uniformly by a constant times \(2^{-j/2}\), giving uniform convergence of the finite-level densities.

In the even case the first bit is **exactly fair**. The density averaged by residue modulo 4 is
\[
 (5/4,5/4,3/4,3/4),
\]
and \(w(d)\ge1\) on the first two classes while \(w(d)<1\) on the last two. Thus total variation is exactly \(1/8\), already obtained by reading **only the second bit of \(D_s\)**. In terms of raw \(s\bmod4\), \(D_s\equiv(\mu/(2a))^2+as\), so this is a known affine calibration of the two-bit register. This single decision bit detects the entire scalar-vs-Haar discrepancy; reproducing the full density still requires the finer address.

## The cost of retaining more than the decision bit

Let \(w_k\) be the density averaged on residue classes modulo \(2^k\), and \(E_k=\int|w-w_k|\) against Haar. The table gives \(w(4d)=3/4+w(d)/2\), and it is constant on every residue mod 8 outside \(4\mathbf Z_2\). Therefore
\[
 E_k=E_{k-2}/8\quad(k\ge3),\qquad
 E_0=E_1=1/4,\quad E_2=3/32 .
\]
Indeed only the \(4\mathbf Z_2\) branch contributes for \(k\ge3\), with measure \(1/4\) and amplitude contraction \(1/2\). At \(k=2\) the class \(d\equiv1\) contributes \(1/16\) (two equally likely values \(1,3/2\)) and the class \(d\equiv0\) contributes \(E_0/8=1/32\). The other classes contribute zero. Thus the exact error of truncating the full law decreases at rate \(2^{-3k/2}\). An exhaustive calculation of \(x^2+yz\bmod64\) on all \(64^3\) triples reproduces the mod-4 and mod-8 densities and these errors through \(k=5\) when compared against the mod-64 law.
