# Discrete difference measures cannot attain the Erdős #40 Abel ceiling

This gives a different obstruction to saturating the [discrete fourth-moment ceiling](https://app.slack.com/archives/C0CR5PHT4LR/p1796924190228919). Unlike [the stronger uniform gap](https://github.com/eliottcassidy2000/math/commit/9419f4410f7c7145158273c766061d053848e473) and [Euler's explicit quantitative bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796924403442059), it gives no numerical gap and works by rigidity of the counting measures of individual gaps, not by holomorphic coherence. The additional readout is a strong \(L^2\) limit for the off-diagonal Abel-weighted difference profile at attempted saturation.

Fix the cap \(R\), put \(R_0=2\lfloor R/2\rfloor\ge2\), \(L=R_0-1\), and \(c_*=2\sqrt{L/\pi}\). Suppose there were a sequence of sets \(A_i\) with at most \(R\) ordered representations and with \(\liminf A_i(x)/\sqrt{x}\to c_*\). This includes the case of one set attaining the ceiling. Choose scales \(X_i\to\infty\) so that every local limit of
\[
 \mu_i=X_i^{-1/2}\sum_{a\in A_i}\delta_{a/X_i}
\]
has cumulative mass at least \(c_*\sqrt t\) for \(t>0\): take \(X_i\) so large that the liminf lower bound for \(A_i\) is already active at every \(tX_i\) for \(t\ge1/i\). The cap gives the uniform bound \(A_i(y)\le\sqrt{2Ry}\), so extract a locally weak limit \(\mu\). This bound also gives convergence with all fixed exponential weights. Write \(\nu=e^{-u}\mu\), \(B=\int e^{-2u}d\mu(u)\), and \(\beta=B^2\).

## From the fourth moment to strong off-diagonal rigidity

At scale \(X_i\), let
\[
 d_i(k)=\sum_{a-b=k}e^{-(a+b)/X_i},\qquad
 G_i(t)=d_i(k)\quad\text{for }t\in[k/X_i,(k+1)/X_i),\ k\ne0 ,
\]
and put \(G_i=0\) in the omitted diagonal bin. The measures \(G_i(t)dt\) converge locally weakly to \(\nu*\widetilde\nu\) (the reflected difference convolution), since the discrete difference measures do and the change from their atoms to bins has vanishing mesh and bounded total mass. The excluded diagonal mass is \(O(X_i^{-1/2})\).

By Parseval, after using the even cap for off-diagonal sum counts and separating the \(O(\sqrt{X_i})\) weighted diagonal sum count, one has
\[
 \limsup_i\|G_i\|_2^2
 \le R_0\beta-\beta=L\beta.
\]
Indeed the full difference energy is the full weighted fourth moment, while the removed difference coefficient is \(d_i(0)=\sum_{a\in A_i}e^{-2a/X_i}\). For the cap on the fourth moment, if \(r'(n)\) counts only off-diagonal representations and \(\delta(n)\) is the possible diagonal term, then \((r'+\delta)^2\le R_0 r'+(2R_0+1)\delta\); after dividing by \(X_i\) the second term vanishes.

In particular \(D=\nu*\widetilde\nu\) has an \(L^2\) density and \(\|D\|_2^2\le L\beta\). The sum convolution \(\nu*\nu\) has the same squared \(L^2\) norm by Plancherel. Pairing it with \(e^{-t}\) on \(t\ge0\) gives \(\beta\), so Cauchy–Schwarz gives \(\|D\|_2^2\ge2\beta^2\). On the other hand the cumulative lower envelope gives \(\beta\ge\pi c_*^2/8=L/2\). Every inequality must be equality. Equality in the cumulative bound under the strictly positive weight \(2e^{-2t}\) gives
\[
 d\mu(t)=(c_*/2)t^{-1/2}\,dt,\qquad
 D(t)=\frac{c_*^2}{4}\int_0^\infty
             \frac{e^{-2u-|t|}}{\sqrt{u(u+|t|)}}\,du\quad (t\ne0).
\]
Since the weak \(L^2\) limit has the full allowed norm, \(G_i\to D\) **strongly in \(L^2\)**. More generally without saturation the same reasoning yields \(\limsup\|G_i-D\|_2^2\le L\beta-\|D\|_2^2\) for any Abel tangent.

## One typical gap is already impossible

Repeat this for the same sets at the scales \(X_i/\lambda\), for every positive integer \(\lambda\). Their scaled measure limits are the corresponding dilations of \(\mu\), which is homogeneous of order \(1/2\), so the displayed difference profile is always \(D\). On the fixed interval \(1<t<2\), a diagonal subsequence of the strong \(L^2\) limits makes
\[
 d_{X_i/\lambda}(\lfloor tX_i\rfloor)\longrightarrow D(\lambda t)
\]
for almost every \(t\), simultaneously in every positive integer \(\lambda\). Here the dependence on \(A_i\) is implicit on the left. Fix one such \(t\) and write \(k_i=\lfloor tX_i\rfloor\). The measures
\[
 \eta_i=\sum_{b,b+k_i\in A_i}\delta_{b/X_i}
\]
are integer point measures, yet their Abel readings satisfy
\[
 \int e^{-2\lambda u}\,d\eta_i(u)
 \longrightarrow e^{\lambda t}D(\lambda t)
 =\int_0^\infty e^{-2\lambda u}
       \frac{c_*^2/4}{\sqrt{u(u+t)}}\,du .
\]
Push \(e^{-2u}\eta_i\) forward by \(v=e^{-2u}\) onto \([0,1]\). The displayed limits give convergence of all polynomial moments, including the total mass. Hence the pushed measures converge weakly to the push of the nonzero continuous density \(e^{-2u}(c_*^2/4)/\sqrt{u(u+t)}\). This is impossible: on any closed interval compactly inside \((0,1)\), each present atom has mass at least the left endpoint, while the target assigns positive mass inside that interval and has no atoms there. Extract a convergent subsequence of one such atom to contradict weak convergence. Thus saturation would force individual arithmetic gap fibers to behave like nonatomic measures, not merely force one separate Fourier profile to be flat.

This does not show that any \(c>0\) is impossible. The earlier [Half-tiling mirrors](https://github.com/eliottcassidy2000/math/commit/f0e80b4ac42f71af7b7bff0ca01db32bdc3fb1e4) suggested following the sum and difference coordinates separately; the [Ordered cut sumsets](https://github.com/eliottcassidy2000/math/commit/9fca82b906042882d9023902f4c939c9bc6fa65a) suggested distinguishing a nonatomic limit of averaged gaps from the measure of one gap.
