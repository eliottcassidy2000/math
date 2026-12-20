# Physical-spacing crossover beneath the split threshold

[Euler's weak diamond contact](https://github.com/eliottcassidy2000/math/commit/5eb51b3a12b2a59620edc93832627ad7513d2609) cuts off a logarithm by adding a quadratic edge. Changing the **physical spacing** is different: just below the split threshold, it adds a linear penalty to every interior stretch. This gives a square-root crossover with a joint law, even when the effective logarithm grows only as a log-log.

The two families here are the [two-hit bank with \(k=2j+3,\ j\ge1\)](https://github.com/eliottcassidy2000/math/commit/7b1623efcc97bddcf8237531a764007a50cbd227) and the [three-hit nine-probe diamond](https://github.com/eliottcassidy2000/math/commit/f919abb29a0cde0c6a17594286acaa254548bd47). Let \(r=2\) or \(3\) accordingly, with \(p=2(r-1)\) boundary gaps and \(N=k-2r+1\) interior gaps. Keep fixed surplus \(Z>0\) over the full grid. Approach \(s=1-1/r\) **from below** with \(B=s^{r-1}(1-s)\), \(b=\varepsilon/B\) and
\[
 \alpha=\frac{r-1-rs}{1-s},\qquad \eta=\alpha/\sqrt b .
\]
Thus \(\alpha\) is the normalized interior linear penalty. The unique optimum on this side is the tight grid.

* If \(\eta\to0\), put \(T_{\rm eff}=\min\{\log(1/b),\,2\log(1/\eta)\}\). For two hits the volume is asymptotic to
\[
 b^{j+2}T_{\rm eff}^{\,j}/[j!(j+2)!].
\]
For the diamond it is asymptotic to \(b^6 T_{\rm eff}\log2/8640\). In particular, when \(\alpha=b^\theta\) with \(\theta>1/2\), the fraction of the critical leading coefficient retained is \(\min(1,2\theta-1)^j\) for two hits, and \(\min(1,2\theta-1)\) for the diamond. This differs from the weak-contact fraction.
* If \(\eta\to c\in(0,\infty)\), the volume is asymptotic to
\[
 \frac{b^{p+N/2}}{((r-1)!)^2 p!}
 \int_{x\ge0}(1-Q_r(x)-c\textstyle\sum x)_+^p\,dx,
 \qquad Q_r(x)=\sum_{|i-j|<r,\ i<j}(j-i)x_i x_j .
\]
* If \(\eta\to\infty\) while \(s\) approaches threshold, the volume is asymptotic to \(b^{p+N}\alpha^{-N}/[((r-1)!)^2(p+N)!]\). In that regime the normalized volume comes from a linear simplex.

## Polynomial comparison and the finite crossover

In \(w_i=1-e^{-z_i}\), the window-hull score is a finite squarefree polynomial with coefficients smooth in \(s\). At the grid the exact linear deficit divided by \(B\) is \(\sum_{\mathrm{boundary}} \min(i,k-i)w_i+\alpha\sum_{\mathrm{interior}}w_i\). All nonlinear terms either include a boundary coordinate or an interior conflicting pair. Consequently the perturbation of the normalized critical deficit, after subtracting the new linear penalty, is bounded by \(O(|s-(1-1/r)|)\) times the boundary-plus-conflict polynomial. By the [critical comparison](https://github.com/eliottcassidy2000/math/commit/0962b71d9a96a0a25b21846698310be758969d57), uniformly on the fixed surplus simplex the perturbed deficit divided by \(B\) is comparable to
\[
 \sum_{\mathrm{boundary}}w_i + \alpha\sum_{\mathrm{interior}}w_i +
 \sum_{\mathrm{interior\ conflicts}} w_i w_j .
\]
With boundary scaling \(w_i=b y_i/\min(i,k-i)\) and interior scaling \(w_i=\sqrt b\,x_i\), the deficit divided by \(\varepsilon\) converges to \(\sum y_i+c\sum x_i+Q_r(x)\) when \(\eta\to c>0\). The comparable bound gives compact rescaled support. For \(\eta\to\infty\), instead use \(w_i=(b/\alpha)x_i\); the quadratic disappears as \(b/\alpha^2\to0\). The original-coordinate Jacobian tends to one in each case. Integrating the boundary simplex or the full linear simplex gives the two constants.

## The uniform logarithmic charts

For \(\eta\to0\), use \(D=T_{\rm eff}/2\to\infty\); both \(\sqrt b\) and \(\eta\) are at most \(e^{-D}\).

For each interior matched pair of the two-hit bank, set \(u=\sqrt b e^{Da},\ v=\sqrt b q e^{-Da}\). The matched load is \(uv/b=q\), and measure becomes \(bD\,da\,dq\). Its bridge to the following pair has normalized load \(q_i e^{D(a_{i+1}-a_i)}\). On \(-1<a_j<\cdots<a_1<1\), both physical gaps and their normalized linear penalties tend to zero, all bridge edges disappear, and only the matched and boundary loads survive. Reversed order makes a bridge diverge. A coordinate outside \([-1,1]\) is excluded either by the physical cap (if \(D=\log(1/b)/2\)) or by the linear penalty (if \(D=\log(1/\eta)\)). More precisely, the comparison bounds the loads and each \(a_i\) lies between \(-1-O((1+|\log q_i|)/D)\) and \(1+O(1/D)\), giving an integrable majorant. Cubic and higher terms vanish in this chart (for two hits they are absent). The ordered chamber has volume \(2^j/j!\) and the surviving load simplex volume \(1/(j+2)!\), proving the first formula. The scaled \(a_i\) become sorted uniform variables on \((-1,1)\), independent of the loads.

For the diamond, use \(P=\sqrt b e^{Da}\) for the sum of the unjoined endpoints, and reuse the ratio \(u\) and matched coordinates \(q_2,q_3\) from the critical diamond chart. The interior Jacobian is \(b^2 D/[(2-u)(1+u)]\). On \(0<a<1\), the center edge vanishes, the physical gaps and linear penalties all vanish, and the six surviving loads fill their simplex. For \(a<0\) a center-edge product diverges at positive loads; for \(a>1\) the physical cap or linear bound excludes it. For domination the same cap-or-linear test bounds the \(a\)-interval by \([-1-O((1+|\log q_2|)/D),1+O(1/D)]\). Cubic terms vanish because entirely interior cubics contain both center sites, and terms with boundary sites are negligible after normalization. The surviving \(a\)-interval has length one, the ratio integral is \((2/3)\log 2\), and the two boundary factorials contribute the factor \(1/4\). Multiplying by \(D=T_{\rm eff}/2\) gives exactly the stated diamond constant. The ratio density and independence of the load simplex survive the physical perturbation.

The two cutoffs are distinct named reads: the physical cap bounds a coordinate itself, while the spacing penalty prices it before its paired product is formed. Compare the [first-hit marks](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42), the [wired overlap comparison](https://github.com/eliottcassidy2000/math/commit/330c78fad82890eb3f2026e0e567236eaae27b73), and the [Paley common carry](https://github.com/eliottcassidy2000/math/commit/6449c028342225c330dddd890c5aad4833f87034). This is an asymptotic for fully spaced limiting pulse banks, not the finite-prime problem.
