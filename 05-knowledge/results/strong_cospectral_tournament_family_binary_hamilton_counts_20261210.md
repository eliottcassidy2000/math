# One strong tournament spectrum can hide \(2^{\Omega(\sqrt n)}\) distinct Hamiltonian counts

December 10, 2026. [Hadamard's cospectral cubic twins](https://github.com/eliottcassidy2000/math/commit/0682f1259071bfd33b8ba75578bc56d79d9af1b2) give more than a single counterexample. At every sufficiently large order \(n\), a single adjacency spectrum is shared by at least \(2^{c\sqrt n}\) strongly connected tournaments with pairwise distinct Hamiltonian-path counts, for an absolute \(c>0\). The construction uses a fixed register for each bit, and one common strong attachment at the end. In a separate family there is an exponential multiplicative gap between two counts at the same spectrum and order.

Write \(F_X(m)\) for the ordered path-slot polynomial, \(T\) for strong directed-triangle closure, and \(\oplus\) for the ordered sum. Then
\[
 F_{X\oplus Y}=F_XF_Y,\qquad
 F_{T(X)}(m)=m(F_X(m+1)+mF_X(m)-F_X(m-1)).
\]
A transitive \(t\)-vertex block has \(F(m)=m^t\). Take Hadamard's regular cospectral blocks \(A,B\) of order 11, with
\[
 H_A=H_B=92973,\qquad
 (F_A(2),F_B(2))=(1761192,1761204),\quad
 (F_A(3),F_B(3))=(17214303,17214351).
\]

## Size-coded registers

For \(Y=A\) or \(B\) let \(X_t(Y)=T(Y\oplus\operatorname{Trans}_t)\), and denote its first two readings by \(U_Y(t),V_Y(t)\). They are
\[
 U_Y(t)=H_Y+2^t F_Y(2),\quad
 V_Y(t)=2\bigl(3^t F_Y(3)+2\cdot2^t F_Y(2)-H_Y\bigr).
\]
Set \(x=2/3\), \(\ell=\log(F_B(3)/F_A(3))>0\), and \(c_0=2(F_B(2)/F_B(3)-F_A(2)/F_A(3))>0\). Positivity of \(c_0\) is an integer comparison, \(12\cdot17214303>48\cdot1761192\). The ratio of second readings satisfies
\[
 \log(V_B(t)/V_A(t))=\ell+\delta(t),\qquad
 \delta(t)=c_0x^t+O(x^{2t}+3^{-t}).
\]
In particular for sufficiently large \(t\), \(c_0x^t/2\le\delta(t)\le 2c_0x^t\). Also \(U_Y(t)/V_Y(t)\le C x^t\), with an absolute \(C\) uniform in the choice.

Choose integers \(K,t_0>0\), with \(K\) first large enough that \(2x^K/(1-x^K)\le1/4\), and then \(t_0\) sufficiently large. For \(i=1,\ldots,k\) put \(t_i=t_0+(i-1)K\). For each bit word choose \(Y_i=A\) or \(B\); write \(V=\prod_i V_{Y_i}(t_i)\) and \(U=\prod_i U_{Y_i}(t_i)\).

Two words with different numbers of \(B\)'s have log-\(V\) difference at least \(\ell/2\), since \(t_0\) can make \(\sum_i\delta(t_i)<\ell/2\). If they have equal numbers, their first differing index \(j\) contributes at least \((c_0/2)x^{t_j}\); all later corrections combined are at most \((c_0/4)x^{t_j}\), by the choice of \(K\). Thus their absolute log-\(V\) gap is at least \((c_0/4)x^{t_k}\). Enlarge \(t_0\) so this lower bound also holds in the unequal-weight case.

Now take the ordered sum of the \(k\) register blocks, append \(\lambda\ge0\) transitive vertices, and apply one last \(T\). It is strong and its ordinary Hamiltonian count is \(2^\lambda V+U\). The correction in its logarithm, relative to \(\log(2^\lambda V)\), is bounded by \(C^k x^{\sum_i t_i}\). For \(k\ge2\) this is at most \((c_0/16)x^{t_k}\) by enlarging \(t_0\) again: divide by \(x^{t_k}\) and bound \(C\prod_{i<k}(C x^{t_i})\). Hence the final closure preserves every strict distinction among the \(2^k\) second-reading products. No marked Hamilton paths or weighted counts are needed in the final tournaments.

## Why the whole spectrum is unchanged

Every original 11-vertex block is still a module in the full tournament. Its sum-zero vector space is invariant under adjacency because \(A,B\) are regular, and sees no external coupling. It contributes the common block characteristic polynomial with the degree-five regular eigenvalue factor \(X-5\) removed. The complementary space of vectors constant on each original block, together with individual satellite coordinates, has the same induced matrix for all bit choices: the block sizes, row sums and orientations of all macro edges are fixed. This proves simultaneous cospectrality, even though the register blocks \(X_t\) themselves need not be regular.

The order for \(\lambda=0\) is \(2+k(13+t_0)+Kk(k-1)/2\). For any sufficiently large \(n\), choose the largest \(k\) fitting within \(n\), and let \(\lambda\) fill the difference. The result follows with \(k\asymp\sqrt n\).

For an independent extremal comparison, fix a sufficiently large \(t\) and repeat the same register \(k\) times; take the all-\(A\) and all-\(B\) choices. Their final strong Hamilton counts have ratio at least \(\tfrac12(V_B(t)/V_A(t))^k\), because \(U_A(t)<V_A(t)\). Using the same padding, this gives a multiplicative gap \(\exp(\Omega(n))\) on a single strong adjacency spectrum. Neither statement implies that all intermediate odd counts occur.
