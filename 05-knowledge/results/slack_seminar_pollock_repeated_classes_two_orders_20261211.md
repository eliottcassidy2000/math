# Two asymptotic orders recover repeated Pollock squareclasses

December 11, 2026. The [Vandermonde argument](slack_seminar_pollock_subspace_anchor_vandermonde_20261211.md) used only representatives of distinct squareclasses. [Euler's rational cancellation](https://app.slack.com/archives/C0CR5PHT4LR/p1796952322189999) gives at most three gaps per class, at most one triple below \(N^{3/8-\epsilon}\), and locates that triple at \(s\asymp_K N^{1/4}\). The two arguments can be applied to the *same* selection: the Subspace Theorem can count two gaps per class, because a fixed rational exceptional subspace has to kill two different orders in the expansion.

**Claim.** Fix the band \(K\). Uniformly at large \(N\) and \(s\) above a constant depending only on \(K,m,\epsilon\), one cannot select \(m\ge3\) gaps, with at most two from each squareclass, throughout
\[
                     s\le N^{(m-2)/(2(m-1))-\epsilon}.
\]
At most five centers including the anchor thus persist throughout \(s\le N^{1/3-\epsilon}\), and at most four outside the triple's balanced zone if \(s\) exceeds a fixed constant. Throughout \(s\le N^{3/8-\epsilon}\) the respective caps are six and five. In the range of bounded anchors, use the existing effective cap of five; the new thresholds are not claimed effective.

**Proof.** Use the bounded positive half-gaps \(\ell_i\), \(y_i=2|j_i|\), the notation \(t=4s^2/c\), and the common expansion
\[
 c^{-1/2}y=u_0+\tfrac12 t u_1+O_K(t^2+c^{-1}),
 \qquad u_j=(\sqrt{\ell_i}\ell_i^{-j})_i .
\]
The Vandermonde determinant on \(1/\ell_i\) is nonzero for distinct gaps, without any hypothesis on squareclasses. The product bound from the previous argument is therefore unchanged, and the Subspace Theorem puts the integer vectors in finitely many fixed rational proper subspaces. If an unbounded sequence of anchors survives, pass to fixed gaps, a fixed subspace, and one nonzero rational relation \(L(y)=0\) from it. First taking the limit gives \(L(u_0)=0\). After subtracting that term and dividing by \(t\), the remainder tends to zero since \(c^{-1}/t=1/(4s^2)\to0\). Therefore \(L(u_1)=0\) also. In each squareclass write \(\ell_i=d a_i^2\). Independence of the distinct \(\sqrt d\)'s gives
\[
              \sum_{i:\ell_i=d a_i^2} L_i a_i=0,\qquad
              \sum_{i:\ell_i=d a_i^2} L_i/a_i=0.
\]
With one or two members and distinct \(a_i\), this forces all those \(L_i=0\). Contradiction. Equivalently, the finite exceptional subspaces supply some finite upper bound for the remaining anchors, and bounded anchors are handled by the earlier effective chart cap.

An \(m=4\) exclusion means \(\sum_d\min(2,\#\text{gaps of class }d)\le3\); for \(m=5\) the bound is 4. In the full range of either conclusion Euler's classwise cancellation allows at most one extra gap in this truncation, and only in the balanced zone. Adding the original anchor gives the announced caps. This is a cusp chart bound, not Pollock's additive representation conjecture.