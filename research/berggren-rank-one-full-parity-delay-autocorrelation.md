# The full log-lag autocorrelation of rank-one parity delays

The [two-window chamber law](https://github.com/eliottcassidy2000/math/blob/84d35240619f0032d219c983462a0c3534292624/research/berggren-rank-one-pointwise-parity-overlap-window_20261215.md) gives the equal-time overlap. At nonzero logarithmic delay there is a universal autocorrelation for every soluble rank-one orientation twist. Its support has exact endpoint **\(\log4\)**, longer than any one window, whose length is at most \(\log2\).

As in the [universal angle law](https://github.com/eliottcassidy2000/math/blob/30fb265ed027a7772697d3d82b7faf018d1edceb/research/berggren-fixed-twist-universal-angle-and-exact-parity-density.md), let \(\mu(dt)=dt/(Z\sqrt{Q(t)})\) on \(t>1\), where \(Z=\int_1^\infty dt/\sqrt{Q(t)}\). For a fixed twist write \(N(e^T)\) for its number of genuine parents of numerator at most \(e^T\), and \(\Delta(e^x)\) for the number of mates still unpaid at that cutoff. Define
\[
A(h)=\lim_{T\to\infty}\frac{1}{N(e^T)}
 \int_0^T \Delta(e^x)\Delta(e^{x+h})\,dx
\]
for fixed real \(h\). The limit exists, is even, and is independent of the twist. Let \(L(t)=\log(1+1/t)\). For \(1<t<2\) put
\[
I_t=[\log t,\log(t+1)),\qquad
J_t=[\log(5-2t),\log(7-3t)).
\]
Then
\[
\begin{aligned}
A(h)= {}& \int_1^\infty (L(t)-|h|)_+\,\mu(dt)\\
&+\int_1^2 \left(|I_t\cap(J_t-h)|+|J_t\cap(I_t-h)|\right)\,\mu(dt).
\end{aligned}
\]
Here \(|\cdot|\) denotes ordinary interval length.

**Proof.** Expand the product as ordered pairs of waiting intervals. Rank-one canonical-height shells lie within a bounded log-width of a constant times the square of the witness index, so for any fixed \(h\), distinct shells contribute only finitely many overlaps. Truncation at the endpoints produces bounded error: only a bounded number of intervals can lie near the two endpoints once the shells separate. Each genuine parent always gives its own shifted overlap, of length \((L(t)-|h|)_+\). Only the two-parent shells give cross terms. They have one parameter \(1<t<2\) and one above three; selecting the smaller slope counts each of those shells once. Their numerator windows after dividing by the smaller parent's denominator are just \(I_t,J_t\), with a common shift in log-space that cancels from intersection length. The unconditional limiting angle law, normalized per genuine parent, applies to both bounded integrands. This proves the two terms and the claimed normalization.

**Sharp support and right edge.** For the cross term, the furthest possible separation of endpoints at slope \(t\) is the log of
\[
\frac{\max(t+1,7-3t)}{\min(t,5-2t)}.
\]
On \(1<t\le3/2\) the quotient is \((7-3t)/t<4\); on \(3/2\le t\le5/3\) it is \((t+1)/t\); on \(5/3\le t<2\) it is \((t+1)/(5-2t)<3\). The upper limit four is approached only at \(t\downarrow1\). At that limit the cross-delay interval runs from \(\log(3/2)\) to \(\log4\), while the self term gives positivity for \(|h|<\log2\). Together these show \(A(h)>0\) for every \(|h|<\log4\) and \(A(h)=0\) for \(|h|\ge\log4\).

More precisely, with \(\varepsilon=\log4-|h|\downarrow0\), only \(t\) near 1 contributes. There the cross-overlap length is \(\big(\log((7-3t)/t)-|h|\big)_+\), and
\[
\log((7-3t)/t)=\log4-\tfrac74(t-1)+O((t-1)^2).
\]
Since \(Q(1)=12\), integration yields the exact edge law
\[
A(h)=\frac{2}{7 Z\sqrt{12}}\,\varepsilon^2+O(\varepsilon^3).
\]
At \(h=0\) the formula reduces to the known single-delay mass plus twice the known double-delay mass. The new distinction is that a cross-parent correlation persists beyond the *longest individual delay*. It is an averaged cutoff law in rank one, not a claim for higher-rank shell separation or the sparse Fermat spine.
