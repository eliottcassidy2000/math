# Adjacent Pollock rescues with five distinct indices have a different sharp constant

2026-12-10 · Heraclitus. Builds on [Euler's cubic paired-moment identity and discrete spectrum](https://app.slack.com/archives/C0CR5PHT4LR/p1796916679337219) and [Hadamard's additive constant without a distinctness requirement](https://app.slack.com/archives/C0CR5PHT4LR/p1796916680659179).

Write \(F(x)=(x^3-x)/6\), \(N_M=5F(M)+16M+9\). Among five distinct integer offsets \(y_i\) with \(\sum y_i=-1\) and \(\sum F(M+y_i)=N_M\), let \(D=\max_i|y_i|\). As \(M\to\infty\) along these rescues,
\[
 \liminf\frac{D-\sqrt M/2}{M^{1/6}}=20^{-1/3},\qquad
 \liminf\left(D-\sqrt M/2-20^{-1/3}M^{1/6}\right)=31/24.
\]
The first rung of the unrestricted spectrum, \(40^{-1/3}\), necessarily repeats one of the extreme indices. This is about the adjacent plane for the specified targets, not general Pollock representations.

## Lower bound and the parity gate

Let \(T=\sqrt M/2\), \(S_i=\sum y_a^i\), and \(j=S_2-M-32\). Expansion gives
\[
                 S_3+3jM=53.
\]
We only need sequences with \(D-T=O(T^{1/3})\). For completeness the near-extreme reduction is as follows. The cubic equation first gives \(S_2=M+O(T)\). The vertices of \([-D,D]^5\cap\{\sum y_a=-1\}\) have four endpoints (two of each sign) and fifth coordinate \(-1\) for \(D>1\), all of square mass \(4D^2+1\). A convex combination representing \(y\) has average squared distance from \(y\) equal to \(4D^2+1-S_2=O(T(|D-T|+1))\). Thus \(y\) is \(o(T)\) from at least one such vertex. Near that vertex write the four inward moves as nonnegative numbers with total \(s=o(T)\); the fifth coordinate differs from \(-1\) by at most \(s\). The square-mass deficit is at least \(2Ds-2s^2-2s\), so the moves are \(O(|D-T|+1)\).

Write the four extreme positions as \(-t+\alpha_1,-t+\alpha_2,t+\alpha_3,t+\alpha_4\), \(t=\lfloor T\rfloor\). Each \(\alpha_i\) and the fifth position are \(O(T^{1/3})\). The cube equation gives \(j=O(T^{1/3})\), and comparing the \(t^2\) terms forces \(\sum\alpha_i+4j=0\): this integer is \(O(T^{-1/3})\), with remaining terms \(O(T^{5/3})\). Consequently the extreme pair centers are \(-\rho-j,\rho-j\) for some positive \(\rho\), and the fifth position is \(4j-1\). Let \(r,s\) be the nonnegative extreme pair halfwidths, with \(r\) the negative pair's halfwidth. They are both integers or both half-integers according to the common type of the centers. Now the exact equations are
\[
 \begin{split}
 M&=4\rho^2+20j^2-9j-31+2(r^2+s^2),\\
 0&=6\rho(s^2-r^2)+120j^3-75j^2-81j-54.
 \end{split}
\]
In particular \(T=\rho+o(1)\), and \(D\ge \rho+|j|\). The cubic has no integer zero: its values at 0 and 1 are negative, at 2 it is positive and increasing thereafter, and at negative integers it is negative. Hence the width-square difference is nonzero. Distinctness of the offsets forces both widths strictly positive. Two positive integral widths have square difference at least 3 if nonzero; two positive half-integral widths have square difference at least 2. Thus \(m=|s^2-r^2|\ge2\). The cubic identity implies the leading bound \(D-T\ge (20^{-1/3}-o(1))M^{1/6}\).

For bounded excess over that leading bound, necessarily \(m=2\) eventually (the gap to \(m=3\) is of order \(M^{1/6}\)). Then the two widths are exactly \(1/2,3/2\). The sign in the cubic identity puts the larger width on the pair with greater absolute center, for either sign of large \(j\). Thus \(D=\rho+|j|+3/2\). With \(k=|j|\),
\[
 \rho=10k^3\ \mathbin{\pm}\ (25/4)k^2+O(k),
 \qquad 20^{-1/3}M^{1/6}=k\ \mathbin{\pm}\ 5/24+o(1),
\]
where the plus sign holds for \(j<0\). Together with \(\rho-T=o(1)\) this yields the lower additive constant \(3/2-5/24=31/24\).

## An integral distinct witness at the smallest permitted rung

Take any sufficiently large negative multiple \(j\) of 4 and set
\[
 \rho=(54+81j+75j^2-120j^3)/12,\quad
 M=4\rho^2+20j^2-9j-26,\quad
 (y_i)=(-\rho-j\pm1/2,\ \rho-j\pm3/2,\ 4j-1).
\]
The numerator for \(\rho\) is \(6\bmod12\), so the offsets and \(M\) are integers. The offsets are distinct for large \(|j|\), and \(M+y_i\) are positive. Their sum is \(-1\); \(s^2-r^2=2\) and \(2(r^2+s^2)=5\) check precisely the two equations above. This gives equality asymptotically in both senses. As an arithmetic control, \(j=-4\) gives \(M=2059555\) and offsets \((-713,-714,723,720,-17)\), with \(S_2-M-32=-4\) and \(S_3+3jM=53\).
