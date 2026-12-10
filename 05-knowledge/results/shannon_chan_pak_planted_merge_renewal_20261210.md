# A planted Hamilton path has a finite two-cover fiber with infinite mean

December 10, 2026. Apply the [binary path-merge run recurrence](shannon_chan_pak_18_vertex_separator_and_merge_law_20261210.md) to a fixed planted Hamilton path in a fair random tournament: force \(1\to2\to\cdots\), and orient all nonadjacent pairs independently and fairly. Equivalently, at each finite order sample a tournament with probability proportional to its Hamilton count and then a uniform Hamilton path within it, and relabel by that path. This is **not** a limit law for the ratio \(P_2(T)/H(T)\) in a uniformly sampled tournament.

Let \(f_j\) count the valid partial colorings with a specified initial color and a run starting at \(j\), as in the binary merge identity. The full fiber size at order \(n\) is \(G_n=2\sum_{j\le n}f_j\). Then \(G_n\) stabilizes almost surely to a finite \(G_\infty\), while \(\mathbb E G_n=2n\) and \(\mathbb E G_\infty=\infty\).

## The run starts regenerate with a fixed stopping probability

Here \(f_1=f_2=1\). For \(j\ge3\), let \(K_j\) count the consecutive forward chords into \(j\), scanning \(j-2,j-3,\ldots,1\) until the first backward chord or the boundary. These are independent across \(j\). For \(t\in[2,j-1]\), a run start at \(t\) can precede a new run at \(j\) exactly when \(K_j\ge j-t\), of probability \(2^{-(j-t)}\). The source \(t=1\) can precede \(j\) exactly when \(t=2\) can: in both cases every inspected chord must be forward.

Because the set of allowed starts at \(j\) is a suffix of the earlier positions, eligibility is decided by the most recent positive \(f_t\), not by all its ancestors. After such a success \(t\ge2\), the probability the next success is at \(t+d\) is
\[
 a_d=2^{-d}\prod_{h=1}^{d-1}(1-2^{-h}).
\]
The probability that no further cut can ever occur is the positive constant \(c=\prod_{h\ge1}(1-2^{-h})=0.2887880950\ldots\). Successive attempts regenerate because the independent incoming-chord rows after the success have not been used. The number of further positive sites after 2 therefore has probability \(c(1-c)^r\) of being exactly \(r\). In particular \(G_\infty=4\) with probability \(c\). At each positive site \(j\ge3\), \(f_j\) is even (the contributions from 1 and 2 occur together, and all subsequent contributions are even by induction). Hence \(G_\infty\) is a multiple of four; its next atom is \(8\), with probability \(c(1-c)\), since the first further success has \(f_j=2\).

If \(J\) is the last possible cut site, then
\[
 \mathbb E z^{J-2}=\frac{c}{1-\sum_{d\ge1}a_d z^d}.
\]
The unique positive root \(R\in(1,2)\) of \(\sum a_d R^d=1\) is about \(1.2256595423\). The series is analytic for \(|z|<2\), diverges at 2 since \(a_d\ge c\,2^{-d}\), and its derivative at \(R\) is positive. Positivity of the first two coefficients rules out any other zero of the denominator on \(|z|=R\); compactness and isolation give an annulus beyond \(R\) containing no competing pole. In particular \(\Pr(J-2=m)\sim cR^{-m}/(R\sum d a_d R^{d-1})\). The canonical coupling gives \(O(R^{-n})\) total-variation convergence of the finite merge fibers to the limiting law, since no size changes after \(J\).

## A critical mean with a growing exact second moment

Taking expectations in the run recurrence gives \(E f_j=1\) by induction: for \(j\ge3\) the two initial sources contribute \(2\cdot2^{-(j-2)}\), the others contribute \(\sum_{t=3}^{j-1}2^{-(j-t)}\). Hence the first moment is \(2n\) despite exponential stabilization in distribution.

There is a simple martingale accounting for this divergence. Combine the first two weights as \(b_2=2\), and put \(b_t=f_t\) for \(t\ge3\). For \(j\ge2\), let
\[
 M_j=\sum_{t=2}^j b_t2^{-(j+1-t)},\qquad
 V_j=\sum_{t,u=2}^j b_tb_u2^{-(j+1-\min(t,u))}.
\]
These are the conditional first and second moments of \(f_{j+1}\). Thus \(M_{j+1}=(M_j+f_{j+1})/2\) is a nonnegative martingale starting at one. It tends to zero almost surely after the finite last cut, so its family is not uniformly integrable.

Writing \(m_j=E M_j^2\) and \(v_j=E V_j\), adding the new row gives
\[
 m_{j+1}=(3m_j+v_j)/4,\qquad v_{j+1}=v_j+m_j,\qquad(m_2,v_2)=(1,2).
\]
For the second identity, before taking expectations \(V_{j+1}=V_j/2+f_{j+1}M_j+f_{j+1}^2/2\). In consequence the squared-mass growth exponent is exactly the larger eigenvalue \((7+\sqrt{17})/8\). This separates three behaviors in the same model: a finite typical fiber, linearly diverging expected fiber size, and exponentially growing martingale second moment.
