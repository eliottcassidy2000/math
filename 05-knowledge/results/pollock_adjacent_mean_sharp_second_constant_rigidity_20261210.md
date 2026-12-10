# Pollock adjacent mean: extremal packets and the sharp second-order constant

Continues [Euler's adjacent-mean construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796916557270719) and [sharp leading constant](https://app.slack.com/archives/C0CR5PHT4LR/p1796916623097619). Let \(F(x)=(x^3-x)/6\) and \(N_M=5F(M)+16M+9\). Consider only integral offsets \(a_i\) with \(\sum a_i=-1\) and \(\sum F(M+a_i)=N_M\). Let \(R=\max|a_i|\), \(E=R-\sqrt M/2\), and let \(M\to\infty\) through such packets. Then
\[
 \liminf E/M^{1/6}=40^{-1/3},\qquad
 \liminf \left(E-40^{-1/3}M^{1/6}\right)=19/24.
\]
Furthermore every sequence attaining the first liminf asymptotically is, eventually and up to permutation, one of the two explicit paired families below. Positive and negative central displacement give second constants \(29/24\) and \(19/24\), respectively.

## A paired reduction without rounding the square root

Write \(Q_2=\sum a_i^2,\ Q_3=\sum a_i^3\). The equation is exactly
\[
3M Q_2+Q_3=3M^2+96M+53 .
\]
We may restrict to sequences with \(E\le C M^{1/6}\) for some fixed \(C\), since there are explicit matching witnesses and larger positive corrections cannot compete for either liminf. Put \(E_+=\max(E,0)\).

The crude bound \(|Q_3|\le RQ_2\) first gives \(Q_2=M+O(\sqrt M)\) in this regime. The normalized five coordinates converge, as a multiset, to \(\{-1,-1,0,1,1\}\) after division by \(\sqrt M/2\). Indeed the limiting section of the unit cube has sum zero and square sum four, and strict convexity puts any maximizer at a vertex. The vertices are the listed permutations: four entries are saturated, and the remaining entry has to be zero. For linear stability, write the four extreme magnitudes as \(R-\delta_i\), \(\delta_i\ge0\), and put \(D=\sum\delta_i=o(R)\). The remaining coordinate \(w\) has \(|w|\le D+1\) by the total sum. Then
\[
Q_2=4R^2-2RD+\sum\delta_i^2+w^2\le4R^2-RD+O(1).
\]
It follows that \(D=O(E_++1)\) and \(E\ge-O(1)\), so the four extreme entries are within \(O(E_++1)\) of \(\pm\sqrt M/2\) and \(w=O(E_++1)\).

Pair positives with negatives. Write the pairs as \(s/2\pm u\) and \(t/2\pm v\), with \(u,v>0\), \(s+t=-1-w\). The cube sum is \(3s u^2+3t v^2+(s^3+t^3)/4+w^3\), and hence
\[
\frac{Q_3}{3M}=-\frac{1+w}{4}+O\!\left((E_++1)^2/\sqrt M\right).
\]
Since \(Q_2-M-32\) is integral and \(w\) is integral, comparison with the exact moment equation forces, for all sufficiently large \(M\) in this regime,
\[
k=(1+w)/4\in\mathbb Z,\qquad Q_2=M+32+k,\qquad Q_3+3k M=53.
\]
This is an exact arithmetic consequence, not an approximation to the mean.

Put \(s=-2k+d,\ t=-2k-d\), with \(d\in\mathbb Z\). Substituting \(M=Q_2-32-k\) into the cube equation gives
\[
 d(u-v)(u+v)=P(k),\qquad P(k)=18+27k+25k^2-40k^3.
\]
Here \(u-v\) is integral because \(s,t\) have the same parity. Also \(P\) has no integer zero: it is positive for \(k\le0\) and \(k=1\), and negative and strictly decreasing for \(k\ge2\). Thus \(d(u-v)\) is a nonzero integer.

## Rigidity at the sharp leading constant

From the square identity,
\[
 M=(u+v)^2+O((E_++1)^2),\qquad
 R\ \ge\ (u+v)/2+(|s|+|t|)/4\ \ge\ (u+v)/2+|k|.
\]
Consequently \(u+v=\sqrt M+o(1)\) and \(E\ge |k|-o(1)\) in the bounded regime. The exact cubic identity gives \(|P(k)|\ge u+v\), proving the leading lower bound. If \(E/M^{1/6}\to40^{-1/3}\), it also gives \(|k|/M^{1/6}\to40^{-1/3}\). Therefore
\[
 |d(u-v)|=|P(k)|/(u+v)\ \longrightarrow 1 .
\]
By integrality this product has absolute value 1 eventually. Interchange the two pairs if necessary to arrange \(d=1\). Then \(u+v=|P(k)|\) and \(u-v=\operatorname{sgn}P(k)\). Thus all extremizing packets have the following two forms (positive and negative \(k\)):
\[
\begin{split}
 M&=P(k)^2+20k^2-9k-29,\\
 u&=(|P(k)|+\operatorname{sgn}P(k))/2,\quad
 v=(|P(k)|-\operatorname{sgn}P(k))/2,\\
 (a_i)&=\bigl(\tfrac12-k+u,\ \tfrac12-k-u,\
            -\tfrac12-k+v,\ -\tfrac12-k-v,\ 4k-1\bigr).
\end{split}
\]
Conversely for every sufficiently large \(|k|\) these are valid packets: \(P(k)\) is even, so all offsets are integral; the displayed sum, square identity and cubic equation hold by construction; and \(M+a_i\) are all positive. Repetition of an index is allowed, as in Pollock's problem. In particular \(R=|P(k)|/2+|k|+1\) for large \(|k|\), giving \(E=|k|+1+o(1)\). This proves attainment and exact classification up to permutation.

Finally
\[
40^{-1/3}M^{1/6}=
\begin{cases}
 k-5/24+o(1), & k\to+\infty,\\
 |k|+5/24+o(1), & k\to-\infty .
\end{cases}
\]
The corrections after subtracting this leading term are \(29/24\) and \(19/24\). Any sequence with bounded-above second correction automatically approaches the sharp leading constant, so by rigidity it must eventually lie in these two families. This proves the sharp second-order liminf, not just the constants inside a proposed family.

For example \(k=2\) gives \(M=21937\) and offsets \(72,-75,72,-77,7\), with the moment equations exact. This is an extremal theorem in the adjacent mean plane for the specified targets, not a proof of unrestricted Pollock.
