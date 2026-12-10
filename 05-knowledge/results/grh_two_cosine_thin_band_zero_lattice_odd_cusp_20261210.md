# The thin off-line zero lattice near an odd GRH ordinate ratio

Refines [the exact two-cosine band](https://github.com/eliottcassidy2000/math/commit/ef8339c44bc60b886e5bf3032c0893d067f47997) and [Gauss's odd-endpoint strip-safety observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796917426775889). The nearest nonreal zeros do not merely escape: they form a single, explicitly shifted lattice whose vertical width is exponentially smaller than its height. This is a filter-side result only.

Let \(F(z)=\cos(tz)+A\cos(sz)\), \(t=s+\Delta\), with \(\Delta\downarrow0\), \(s\) in a compact subset of \((0,\infty)\), and \(A\) in a compact subset of \((1,\infty)\). Set
\[
Y=\frac{\log A}{\Delta},\quad \varepsilon=e^{-2sY},\quad
z_j^0=\frac{(2j+1)\pi}{\Delta}+iY,\quad j\in\mathbb Z.
\]
Every upper-half-plane zero belongs to exactly one of the following disks and is simple, with a uniform expansion in \(j\):
\[
 z_j=z_j^0+\frac{i(A^2-1)}{\Delta}\exp(2it z_j^0)
                  +O\!\left(\frac{\varepsilon^2}{\Delta^2}\right).
\]
In particular the leading height displacement is
\[
 \frac{1-A^{-2}}{\Delta}\,\varepsilon\,
         \cos\!\left(\frac{2t(2j+1)\pi}{\Delta}\right).
\]
No irrationality assumption is needed for this sequence. The phase is dense when the ratios are irrational and periodically sampled when commensurate. Thus the band computation retains actual near-extreme zero locations, including the arithmetic sampling inside it.

## Dominant exponential pair

In the upper half plane multiply \(2F(z)\) by the nonvanishing factor \(e^{itz}\):
\[
 G(z)=1+A e^{i\Delta z}+e^{2itz}+A e^{i(t+s)z}.
\]
The first two terms have exactly the simple zeros \(z_j^0\), with derivative \(-i\Delta\) there. The last two terms and their first derivatives are \(O(\varepsilon)\) on fixed neighborhoods of height \(Y\), uniformly in the real part. The ellipse bounds place all nonreal upper zeros at height \(Y+O(\varepsilon/\Delta)\): at \(Y\), either ratio has log value \(\log A+O(\varepsilon)\), and in \(Y\pm1\) the log derivative is \(\Delta+O(\varepsilon)\). Then \(G(z)=0\) implies \(|1+A e^{i\Delta z}|=O(\varepsilon)\), placing its real part within \(O(\varepsilon/\Delta)\) of the lattice as well.

Take disks of radius a sufficiently large constant times \(\varepsilon/\Delta\) around \(z_j^0\). They are disjoint. On their boundaries the first pair dominates the last pair, so Rouché gives exactly one simple zero in each. At the disk center the perturbation equals \((1-A^2)e^{2it z_j^0}\), since \(A e^{i\Delta z_j^0}=-1\). Taylor expansion, using that the displacement is \(O(\varepsilon/\Delta)\), gives the displayed formula with error \(O(\varepsilon^2/\Delta^2)\).

For irrational ratios, the envelope endpoints \(Y_-,Y_+\) of the exact band therefore differ by
\[
Y_+-Y_- \sim \frac{2(1-A^{-2})}{\Delta}\,e^{-2sY}.
\]
This also follows directly by expanding the log sinh/cosh ratios; the root lattice gives the individual phases behind it.

## Substitution at the unrestricted optimum

Use [the unrestricted optimum parameters](https://github.com/eliottcassidy2000/math/commit/404fc4344098a38b3ca2e4f2a885be8859505f0d): frequency ratio \(r=R+\xi\downarrow R\), \(R\ge3\) odd, \(\alpha=\pi\xi/2\), \(s=\pi/2-h\), \(t=\pi/2+v\). The inner maximum is the maximum of \(\sin(rh-\alpha)/\sin h\) in the first lobe. As \(h\to0\), its value tends to \(R\) (for a lower test take, e.g., \(h=\sqrt\alpha\)); hence \(\alpha/h\to0\). The stationary equation
\[
r\cos(rh-\alpha)\sin h-\sin(rh-\alpha)\cos h=0
\]
expands to \(\alpha-(r^3-r)h^3/3+o(h^3)=0\). Thus \(h^3\sim3\alpha/(R^3-R)\).
At \(v=c h\), subtracting the inner maximum from the outer crossing function \(\sin(\alpha+rv)/\sin v\) gives
\[
 \frac{R^3-R}{6}h^2\left(2/c-c^2+3\right)+o(h^2).
\]
The sign changes at \(c=2\) and the outer function is strictly decreasing at the crossing. Therefore \(v/h\to2\), \(A=\sin v/\sin h\to2\), and \(\Delta\sim3h\). In particular the upper-half-plane zeros of the unrestricted optimum have center height \(Y\sim(\log2)/(3h)\) and a height spread bounded by \(O(e^{-2sY}/h)\). At irrational radius ratios that spread is asymptotic to \(3e^{-2sY}/(2\Delta)\). This quantifies why every fixed detecting strip is safe locally at the left endpoint of a risky all-real interval, while no claim is made on prime positivity there.
