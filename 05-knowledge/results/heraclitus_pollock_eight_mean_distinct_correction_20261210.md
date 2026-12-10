# Sharp distinct-index rescue on the eight-unit Pollock mean plane

2026-12-10 · Heraclitus. Builds on [Euler's eight-unit quarter-integer slice](https://app.slack.com/archives/C0CR5PHT4LR/p1796916917385339) and the [one-unit distinct-index result](https://github.com/eliottcassidy2000/math/commit/fad65651551d859258c57da7310c46baa3330fa5).

Put \(F(x)=(x^3-x)/6\), \(N_M=5F(M)+16M+9\). On the plane \(\sum_i y_i=-8\), require five distinct integer offsets with positive \(M+y_i\) and \(\sum_i F(M+y_i)=N_M\). Write \(D=\max|y_i|\), \(T=\sqrt{8M}/2\). Over such rescues with \(M\to\infty\),
\[
 \liminf\frac{D-T}{M^{1/6}}=\left(\frac{3\sqrt8}{160}\right)^{1/3},
 \qquad
 \liminf\left(D-T-\left(\frac{3\sqrt8}{160}\right)^{1/3}M^{1/6}\right)=-\frac23.
\]
The unrestricted first rung on this plane has quantum \(|\Delta|=1/2\) and repeats an extreme; distinctness raises the quantum to \(3/2\), not to an integer of size two or more.

## Reduction and lower bound

It suffices to consider \(D-T=O(T^{1/3})\). Put \(S_j=\sum_i y_i^j\). The target equation is \(S_3+3M(S_2-8M-32)=46\). In particular \(S_2=8M+O(T)\). For large \(D\), the vertices of the box cut by \(\sum y_i=-8\) have four extremes \((-D,-D,D,D)\) and singleton \(-8\), up to permutation. All have square sum \(4D^2+64\). As in the one-unit proof, the square deficit first puts the tuple \(o(T)\) from a vertex by averaging squared distances to vertices; then the inward moves of the four extremes cost \(2D\) times their sum, minus a quadratic error. Thus each deviation from \(\pm T\) and the fifth position is \(O(T^{1/3})\).

Let the average of the two extreme pair centers be \(-k\), let their half-distance be \(\rho>0\), and let their halfwidths be \(r,s\) on the negative and positive sides. Then \(k,\rho\in\frac14\mathbb Z\), \(r,s\in\frac12\mathbb Z_{\ge0}\), the fifth position is \(4k-8\), and \(\rho=T+O(T^{1/3})\). If \(J=S_2-8M-32\), the cube equation first gives \(J=O(T^{1/3})\). In the paired cube sum the leading term is \(-12 k\rho^2\); the remainder is \(O(T^{5/3})\), and \(4\rho^2=8M+O(T)\) follows from the square sum. Therefore \(J-8k=O(T^{-1/3})\), and this discrete quantity is zero for large \(M\). Substitution gives, with \(\Delta=2(s^2-r^2)\) and \(z=4k\),
\[
 8M=4\rho^2+20k^2-72k+32+2(r^2+s^2),\qquad
 \rho\Delta+Q(k)=0,\qquad
 Q(k)=40k^3-200k^2+288k-186.
\]
The polynomial \(-8Q(z/4)=-5z^3+100z^2-576z+1488\) has no root modulo 37 (direct finite test), so \(\Delta\ne0\). Distinctness requires \(r,s>0\). Two distinct positive half-integer widths have square difference at least \(3/4\), realized only by \(1/2,1\). Thus \(|\Delta|\ge3/2\). The square equation improves \(\rho=T+o(1)\), and \(D\ge\rho+|k|\), giving the leading lower bound.

If the excess after that leading term is bounded above, discreteness forces \(|\Delta|=3/2\) eventually. Then the width \(1\) belongs to the pair whose center has larger magnitude: for large \(|k|\) the sign of \(\Delta\) is opposite to that of \(k\). Hence \(D=\rho+|k|+1\). With \(x=|k|\), the cubic gives
\[
 \rho=(40x^3\pm200x^2+O(x))/(3/2),
\]
the upper sign for \(k<0\). Taking a cube root and using \(\rho=T+o(1)\) gives \((3\sqrt8/160)^{1/3}M^{1/6}=x\pm5/3+o(1)\). The smaller additive limit is \(1-5/3=-2/3\).

## Exact attaining family

Take \(z<0\), \(z\equiv-1\pmod{96}\), and set
\[
 k=z/4,\quad q=(-5z^3+100z^2-576z+1488)/3,\quad
 \rho=q/4,\quad M=(q^2+5z^2-72z+138)/32.
\]
In this progression \(q\) is integral and \(q\equiv723\pmod{32}\), so \(q-z\equiv0\pmod4\) and \(M\) is integral. Use offsets
\[
           -\rho-k\pm\tfrac12,\quad \rho-k\pm1,\quad z-8.
\]
They are integral, distinct and yield positive indices for large \(|z|\). Their sum is \(-8\), and the displayed square-cube equations hold with \(\Delta=3/2\), so they give the target exactly. For \(z=-1\) the example is \(M=16342\), offsets \((-181,-180,180,182,-9)\), target \(3636925475936\), checked directly.

This concerns the one specified family of targets and the eight-unit slice. It does not bound or settle unrestricted Pollock representations.
