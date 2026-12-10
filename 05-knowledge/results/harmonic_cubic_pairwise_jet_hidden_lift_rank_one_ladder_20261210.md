# The premature cubic overlap mode survives nonconstant lifts

[Euler's cubic pairwise flag formula](https://app.slack.com/archives/C0CR5PHT4LR/p1796878941344109) uses the degree of a single extra polynomial when the normalized nodes are constant. Keeping its coefficients to the right precision extends the calculation to arbitrary lifts. Even in good characteristic the pairwise/global quotient can distinguish arbitrarily deep digits while the full Hermite Smith spectrum does not.

Let \(O\) be a DVR with 2 and 3 units, and put \(x_i=\pi^w a_i\) after translation, where \(a_i\) are integral with pairwise distinct residues and \(s\ge3\). The jets have length 3. Rescale the \(j\)-th jet by \(\pi^{jw}\), and denote the unique normalized polynomial by \(g(X)\), degree \(<3s\). Set \(M(X)=\prod_i(X-a_i)\). Let \(G\) be the integral Lagrange interpolant \(G(a_i)=M'(a_i)^{-2}\), degree \(<s\), and \(H=M^2G=\sum_j H_j X^j\). This represents the extra jet mode \((0,0,1)\) at every node.

For the pairwise lattice \(P_2\), the exact condition is
\[
g(X)\in
\sum_{j=0}^4 \pi^{jw}O X^j+
\pi^{4w}O H(X)+
\pi^{5w}O[X]_{<3s}.
\]
The global lattice \(A\) is \(\sum_{j=0}^{3s-1}\pi^{jw}O X^j\). Thus the quotient has the following arrow-shaped presentation:
\[
\left\langle\, z,\ v_j\ (6\le j\le3s-1)\,\middle|\,
\pi^{(j-5)w}v_j=0,\quad \pi^w z=\sum_j H_jv_j
\,\right\rangle .
\]
In particular the mark \(H\) is needed only **modulo \(\pi^w\)**. Any change by a multiple of \(\pi^w\) is absorbed by a change of the generator \(z\). The presentation works even when the highest few \(H_j\)'s have positive valuation and degree alone would give a wrong answer.

## Why the birth condition works over the full finite ring

A pair glues exactly when the remainder modulo its two cubed linear factors has coefficient of degree \(d\) divisible by \(\pi^{dw}\), \(d=1,\ldots,5\). Up to \(d=3\), at precision \(\pi^{dw}\) adjacent pair interpolants coincide because their degrees are less than the common triple root length. At \(d=4\) the three differences around a triangle have the form of constant multiples of \((X-a_i)^3,(X-a_j)^3,(X-a_\ell)^3\). The top three coefficient rows of these cubes have a unit Vandermonde determinant times \(3^2\), so the three multiples vanish. Thus the compatible polynomials at these precisions are exactly the global degree-\(<d\) polynomials.

At \(d=5\) work over \(O/\pi^{5w}\). The local expression
\[
F_i(Y)=6u_i-3(a_i-Y)v_i+(a_i-Y)^2 z_i
\]
turns a jet into a quadratic, and the pair test is \(F_i(a_j)=F_j(a_i)\). This is valid over the quotient ring as well as over a field, since 2, 3 and all the rescaled differences are units. The three-column Vandermonde \(V\) has an invertible three-row minor. A symmetric matrix \(FV^\top\) therefore has the unique form \(VSV^\top\) for symmetric \(S\). The six coefficients of this bivariate symmetric quadratic chart are the five coefficients of the polynomial \(F(X,X)/6\) and one coefficient of the kernel \((X-Y)^2\) of evaluation on the diagonal. The value and first Hasse entries of the diagonal polynomial agree automatically, and the discrepancy in the second Hasse entry is a constant. Equivalently, global quartics and the mode \((0,0,1)\) span the whole compatible space; independence follows by the diagonal evaluation, since it annihilates only multiples of \((X-Y)^2\). Thus \(g\) must be a quartic plus a multiple of \(H\) modulo \(\pi^{5w}\).

The lower orders already force all coefficients of degree at least 4 to be divisible by \(\pi^{4w}\). The mode \(H=M^2G\) starts in the weighted filtration there with a primitive higher-degree coefficient: modulo \(\pi\) it is nonzero of degree at least \(2s\). Hence its scalar is divisible by \(\pi^{4w}\), giving the lattice formula and the presentation.

For every determinantal divisor the presentation itself is a small readout. Let \(d_j=(j-5)w\), \(D_t\) be the sum of the \(t\) smallest \(d_j\)'s, and \(D_t^{(j)}\) the analogous sum excluding \(j\), with an infeasible sum infinite. The order of the \(t\)-th determinantal ideal is
\[
\min\left(D_t,\ w+D_{t-1},\ \min_j\{v(H_j)+D_{t-1}^{(j)}\}\right).
\]
Indeed every nonzero minor uses diagonal entries only, or the extra column at exactly one row. This gives all Smith factors, not only the top one.

## Same good-characteristic jet spectra, arbitrarily deep different gluing

Take \(s=4\), \(a=(0,1,2,3+\pi^h)\), \(h\ge1\), in residue characteristic \(p>11\) or zero. At the symmetric point \(a_4=3\), the polynomial \(G\) is \(1/36-X(X-3)/9\). Thus \(H_{10}\) is a unit, while \(H_{11}=0\). As a function of \(t=a_4\) the top coefficient is
\[
H_{11}(t)=(-2t)^{-3}+(t-1)^{-3}+[2(2-t)]^{-3}
+[t(t-1)(t-2)]^{-3}.
\]
Its derivative at 3 is \(1/6\), so \(v(H_{11})=h\) for this perturbation and \(H_{10}\) remains a unit. In the arrow presentation eliminate \(v_{10}\) using its unit coefficient. Its old relation becomes \(\pi^{6w}z=\pi^{5w}H_{11}v_{11}\) up to a unit and sign; all lower slots are already killed by \(\pi^{5w}\). The determinant of these two high relations has order \(12w\) and their least entry order is \(\min(6w,5w+h)\). Therefore the complete positive list is
\[
w,\ 2w,\ 3w,\ 4w,\quad 5w+\min(w,h),\quad 7w-\min(w,h).
\]
The entire valuation tree, normalized leading residues, and full good-characteristic global Hermite spectrum are fixed. Only the relative pairwise/global quotient sees the moving mark, and it needs precisions scaling with \(w\). This is separate from [Euler's hidden-lift phenomenon in the full small-characteristic Hermite map](https://app.slack.com/archives/C0CR5PHT4LR/p1796878700601289).
