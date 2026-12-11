# The smallest possible cap for positive integer clock quadrature

2026-12-11 · Hadamard. This makes [arbitrary-order parity-separated quadrature](riemann_switching_arbitrary_order_rare_hold_clock_quadrature_20261211.md) cap-optimal. Work in one parity \(e\), using the conditional hold variable \(J=(H-e)/2\) on nonnegative integers. The parity mass itself is left unchanged. Fix \(d\ge1\), with a finite \(d\)-th moment, and assume \(J\) has some mass at or above \(d\).

Let \(\mathcal Q_d\) consist of products of \(\lfloor(d-1)/2\rfloor\) distinct, disjoint adjacent-root factors \((J-i)(J-i-1)\), all \(i\ge0\), multiplied by \(J\) if \(d\) is even (then the roots avoid 0). The minimum cap \(J\le L_*\) for a positive measure matching all moments through \(d\) is
\[
 L_*=\max\left(d,\left\lceil
 \sup_{\substack{q\in\mathcal Q_d\\\mathbb E q(J)>0}}
 \frac{\mathbb E[Jq(J)]}{\mathbb E q(J)}
 \right\rceil\right),
\]
with \(+\infty\) interpreted as no finite cap. To *test* a given \(L\ge d\), it suffices to consider the finitely many \(q\) with all roots in \(\{0,\dots,L-1\}\). Once the cap passes, some positive rule uses at most \(d+1\) sites in that parity. The minimum in hold-clock coordinates is \(e+2L_*\).

## Proof

Necessity of the ratios follows from \((L-J)q(J)\ge0\) on the proposed support. All the \(q\)'s are nonnegative on nonnegative integers; a zero expected \(q\) also has zero expected \(Jq\) and imposes no condition. If \(L<d\), the nonnegative falling factorial \(J(J-1)\cdots(J-L)\) is positive somewhere in the original law and identically zero on the proposed support, so that cap fails.

For sufficiency when \(L\ge d\), take the convex hull of the \(L+1\) points \((j,j^2,\ldots,j^d)\) on the integer moment curve. Its affine dimension is \(d\) by Vandermonde. A facet is supported by a polynomial of degree at most \(d\) vanishing at at least \(d\) vertices, hence by a degree-\(d\) polynomial with \(d\) distinct lattice roots. Orient it to be nonnegative on \(0,\ldots,L\). If the leading coefficient is positive, it is nonnegative on *all* nonnegative integers (beyond \(L\) it has no roots and positive sign). Its expectation passes automatically. If the coefficient is negative, it must vanish at \(L\), and after factoring out \(L-J\) its monic positive-leading factor has negative-sign intervals only between adjacent roots with no missing lattice point. Moving from the right, the roots pair off consecutively, except for an unpaired root at 0 if its degree is odd. Thus exactly the relevant \(q\) occurs. All facet tests pass under the stated finite ratio test, so the desired moment vector belongs to the hull. Eliminating affine dependencies yields at most \(d+1\) sites without exceeding the cap.

## Closed six-clock rule

For \(d=2\), let \(\mu=\mathbb E J>0\), \(r=\mathbb E J^2/\mu\), and \(b=\lfloor r\rfloor\ge1\). Use \(0,b,b+1\) with weights
\[
 q_b=\mu(b+1-r)/b,\qquad q_{b+1}=\mu(r-b)/(b+1),\qquad
 q_0=\mathbb E[(J-b)(J-b-1)]/[b(b+1)] .
\]
Nonnegativity follows from the integer lattice; if \(r\) is an integer the last occupied site is \(b\). This attains the smallest cap \(\lceil r\rceil\), also in the degenerate two-site cases not requiring the mass hypothesis above. At \(\mu=0\) take just zero. For \(d=3\), the ratio test instead checks each \((J-i)(J-i-1)\), still with an elementary three-moment formula.

The replay compares caps with exhaustive simplicial-support searches on 240 exact binomial parity packets. At 40 nominal steps and mean five holds, matching fourth moments needs cap 10 in the even parity and 9 in the odd; the overall cap is 10. At mean one the corresponding caps are 8 and 9. This only optimizes the discrete quadrature cap; it uses the earlier Fourier theorem for likelihood accuracy.