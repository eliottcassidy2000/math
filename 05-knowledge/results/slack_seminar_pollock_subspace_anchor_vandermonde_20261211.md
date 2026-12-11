# Polynomial anchor range from a Vandermonde readout

December 11, 2026. This is a noneffective complement to Euler's effective simultaneous-Pell improvement in the seminar, and was inspired by Hadamard's [two-place Subspace Theorem on the Collatz fork](hadamard_collatz_fork_two_place_subspace_complexity_20261211.md). Instead of applying the theorem to each chart approximation separately, remove the terms common to all charts before multiplying the linear forms.

Fix the Pollock square-root band constant \(K\). For every \(\epsilon>0\), the conclusions of the [growing-anchor chart cap](slack_seminar_pollock_effective_growing_anchor_chart_cap_20261211.md) hold throughout
\[
                 1\le s\le N^{1/4-\epsilon}.
\]
Thus there are at most five centers, and at most three if \(s>C_K/4\). The new threshold in \(N\) need not be effective. More generally, the *presence of \(m\) distinct gap squareclasses*, for \(m\ge3\), forces \(s>N^{(m-2)/(2(m-1))-\epsilon}\) for large \(N\); the first three exponents are \(1/4,1/3,3/8\). These are necessary conditions for the exceptional rational-ratio band, not statements about representing all integers by solid numbers.

## Proof

Use the same exact comparison \(4z_i^2=\ell_i c+\ell_i^2+4s^2\), where the \(\ell_i\) are the positive integer half-gaps \(h_i/2\) and \(c=3N+O_K(\sqrt N)\). All half-gaps belong to a fixed bounded set depending on \(K\). Indeed \(16j_h^2=16s^2+2hc+h^2\) and the band bounds all gap magnitudes; since \(s^2=o(c)\), any nonzero negative gap makes the right side negative. Take \(y_i=2|z_i|\).

If two gaps \(\ell_i,\ell_j\) are in the same squareclass, write \(\ell_i=d a_i^2,\ell_j=d a_j^2\) with \(d\) squarefree. Cross multiplication gives
\[
 (a_j y_i-a_i y_j)(a_j y_i+a_i y_j)
 = (a_j^2-a_i^2)(4s^2-\ell_i\ell_j).
\]
Unless \(\ell_i\ell_j=4s^2\), the first integer factor has magnitude at least one; the second is \(\asymp_K \sqrt c\). This forces \(c\ll_K(1+s)^4\). The excluded equality is exactly a repeated root. Consequently below \(N^{1/4-\epsilon}\) any three distinct roots must be in three distinct squareclasses.

Now take \(m\) half-gaps in distinct squareclasses. Write \(t=4s^2/c\) and \(u_k=(\sqrt{\ell_i}\ell_i^{-k})_{i=1}^m\). For \(0\le j\le m-1\), take the dual basis forms \(L_j\) to the vectors \(u_0,\ldots,u_{m-1}\). This matrix is the Vandermonde on \(1/\ell_i\), multiplied by the diagonal of the positive square roots, so its inverse is fixed and algebraic. Componentwise,
\[
 \frac{y_i}{\sqrt c}=\sqrt{\ell_i}\sqrt{1+t/\ell_i+\ell_i/c}.
\]
The last term \(\ell_i/c\) inside the square root changes the vector by \(O_K(1/c)\). Truncating the binomial expansion in \(t\) before order \(j\) therefore gives
\[
 |L_0(y)|\ll_K \sqrt c,\qquad
 |L_j(y)|\ll_K \sqrt c\, (t^j+c^{-1})\quad(1\le j<m).
\]
If \(s\le N^{(m-2)/(2(m-1))-\epsilon}\), then \(t\ll c^{-1/(m-1)-2\epsilon}\). At \(\epsilon=0\), the exponents \(\min(j/(m-1),1)\) sum to \(m/2\). For \(\epsilon>0\), the sum strictly increases (already the first term increases). The product of the \(m\) forms is therefore a fixed negative power of \(c\), hence of \(\|y\|_\infty\). By [Schmidt's Subspace Theorem](https://www.sciencedirect.com/science/article/pii/0022314X71900011) the integer vectors lie in a finite union of proper rational subspaces. But \(c^{-1/2}y\to u_0\), and square roots of distinct positive squareclasses are linearly independent over \(\mathbb Q\) (they are distinct characters in a multiquadratic field). No one of those proper subspaces can contain infinitely many such vectors. There are finitely many choices of bounded gaps, proving uniform finiteness.

In the range \(s\le N^{1/4-\epsilon}\), the two steps exclude three distinct roots even without knowing the gap squareclasses in advance. Each repeated root contains at most two gaps, paired by \(h h'=16s^2\). For \(s>C_K/4\) the bounded gaps cannot pair at all. Counting the anchor gives the claimed caps. The elementary repeated-squareclass comparison and the higher-dimensional cancellation are complementary: the former removes degenerate rational directions before the latter is applied.