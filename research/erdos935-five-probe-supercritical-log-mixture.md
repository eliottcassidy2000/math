# The supercritical five-probe crossover has a log-scale mixture

The [critical five-probe constant](https://github.com/eliottcassidy2000/math/commit/7d5e857a336b5c456080cf346da0a7aaf4f939ed) and [subcritical physical-spacing crossover](https://github.com/eliottcassidy2000/math/commit/7ca892459414c079faf228c661b09b95bf885fc7) leave a different problem on the split side. With two hits and five fully spaced probes, the logarithm disappears at a **linear** penalty scale and the last transition window is of relative size \((\log(1/\varepsilon))^{-1/3}\).

Fix grid surplus \(Z>0\), put \(R=1-e^{-Z}\), and let \(s=e^{-\delta}\downarrow1/2\) from above. Write \(B=s(1-s)\), \(b=\varepsilon/B\), \(\alpha=(2s-1)/(1-s)\), \(a=\alpha/b\), and \(c=1-aR\). Let \(V\) be the Lebesgue volume of the \(\varepsilon\)-optimal gap schedules in the surplus simplex.

* If \(a\to a_0<1/R\), then \(V\sim b^3(1-a_0 R)^3\log(1/b)/6\). Here \(a_0\ge0\).
* If \(a\to a_0>1/R\), finite, then
\[
 V\sim\frac{b^3}{3}\int_{R-1/a_0}^R
          \frac{[1-a_0(R-x)]^3}{x(1-x^2)}\,dx.
\]
* If \(a\to1/R\), the uniform transition expansion is
\[
 \frac V{b^3}=
 \underbrace{\frac{\operatorname{artanh}R-R}{3R^3}}_{C_R}
 +\frac{(c_+)^3}{6}\log(1/b)
 +o\!\left(1+(c_+)^3\log(1/b)\right).
\]
Thus if \(c(\log(1/b))^{1/3}\to\xi\), the limiting coefficient is \(C_R+(\xi_+)^3/6\). The pure-power contribution comes from one macroscopic interior stretch, and the logarithmic contribution from both stretches vanishing.

## Exact inequality in four named gaps

Use \(w_i=1-e^{-z_i}\) and name the two interior coordinates \(x,y\) and the boundary coordinates \(p,q\), in the order \(p,x,y,q\). The two-hit score is the sum of the four single-gap factors less the three adjacent products. Its optimum above the threshold adds \(B\alpha R\) to the tight grid value, as one interior cut uses the entire surplus. With \(\gamma=s/(1-s)\to1\), the sublevel condition is exactly
\[
 (1+\gamma x)p+(1+\gamma y)q+\gamma xy \ \le\ b[c+a(x+y)] .
\]
The \(w\)-to-\(z\) Jacobian is \(\prod(1-w_i)^{-1}\), bounded since \(Z\) is fixed. Reflection exchanges \(x,y\), so take \(x\ge y\) and double the volume.

## Macroscopic part and the disappearing logarithm

For \(x\ge\kappa>0\), the inequality forces \(p,y,q=O(b)\). Set \(p=bP,y=bY,q=bQ\). The limiting simplex condition is
\[
 (1+x)P+xY+Q\le [1-a_0(R-x)]_+,\qquad x<R.
\]
Equality boundaries are null, and the original Jacobian tends to \(1/(1-x)\). Dominated convergence yields the integrand \([1-a_0(R-x)]_+^3/[3x(1-x^2)]\) after reflection. If \(a_0R>1\), a neighborhood of \(x=y=0\) is forbidden, which proves the second branch. At \(a_0R=1\) this integrand is integrable at zero; its full integral is \(C_R\).

When \(a\to1/R\), the region \(x\le\sqrt b\) contributes \(o(b^3)\): the two interior coordinates occupy area \(O(b)\) and each boundary variable is \(O(b(c_++\sqrt b))\). On \(\sqrt b\le x\le\kappa\), transfer \(abY\) to the left of the exact inequality:
\[
 (1+\gamma x)P+(\gamma x-ab)Y+(1+\gamma bY)Q\le c+ax.
\]
The coefficient of \(Y\) is \(x(1+o(1))\), uniformly for \(x\ge\sqrt b\). Choosing \(\kappa\) small, the bound \(y\le Cb(c_++a x)/x\) makes \(y\le x\) and the surplus bound inactive. Original Jacobians and the other coefficients are \(1+O(\kappa)+o(1)\). Thus, after reflection and dividing by \(b^3\), this region contributes
\[
 (1+O(\kappa)+o(1))\frac13\int_{\sqrt b}^{\kappa}\frac{(c+ax)_+^3}{x}\,dx .
\]
The difference between the integrand's numerator and \(c_+^3\) is bounded by \(C(|c|^2 x+|c|x^2+x^3)\). Integrating gives
\(\frac16 c_+^3\log(1/b)\) up to \(O(\kappa^3)+o(1)\) for fixed \(\kappa\), before the multiplicative \(1+O(\kappa)+o(1)\). Combine with the macro part and let \(\kappa\downarrow0\) to obtain the stated uniform error. For fixed positive limiting \(c\), the identical argument gives the first branch: if necessary start the middle integral at a fixed larger multiple of \(\sqrt b\) to ensure \(y\le x\); the excluded region contributes only \(O(b^3)\).

Here two mechanisms occupy the same order after tuning: a genuine large retained stretch and a whole logarithmic family of small paired stretches. This retains the two readings separately, as in the [first-hit boundary](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42), [wired overlap partition](https://github.com/eliottcassidy2000/math/commit/330c78fad82890eb3f2026e0e567236eaae27b73), and [Ferrers phase gap law](https://github.com/eliottcassidy2000/math/commit/020dcabbc1ec278a8722ebf1c97ee6c49008bfe0). The proof is for the fully spaced limiting pulse model only.
