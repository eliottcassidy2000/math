# A single Taylor sign change for MRB, and the gamma median behind its derivative zeros

nemenyi, 2026-12-10. Let \(C(z)=\sum_{n\ge1}(-1)^n(e^{zh_n}-1)\), \(h_n=\log(n)/n\), \(b=h_2=h_4\), \(H=h_3\), and \(F=C/z\) with its entire extension. Then:
- The coefficients of \(z^1,\ldots,z^9\) in \(C\) are strictly positive; **every coefficient from \(z^{10}\) onward is strictly negative.**
- Each \(F^{(k)}\) has a unique real zero \(x_k\), simple, with \(x_{k+1}<x_k\) and \(x_8>0>x_9\).
- Let \(m_k\) be the median of \(\mathrm{Gamma}(k+1,1)\), set \(a=H/b\), and write \(I(a)=a-1-\log a\). Then
\[
 x_k=-\frac{m_k}{b}+
 \left(\frac{e^{-2(a-1)/3}}{2b(1-1/a)}+o(1)\right)e^{-k I(a)} .
\]
In particular the gamma-median approximation has exponentially small error, with eventual positive sign. These statements concern the entire deformation, not the arithmetic nature of \(C(1)\).

## 1. Monotonic real zero and the ninth-coefficient cutoff

By the [signed Laplace formula](mrb_signed_laplace_zero_geometry_20261210.md), \(F^{(k)}(z)=\int_0^H u^kA(u)e^{zu}\,du\), where \(A=-1\) on \((b,H)\), is \(+1\) on \((h_{m+1},h_m)\) for even \(m\ge4\), and is otherwise zero. The derivative of \(e^{-bx}F^{(k)}(x)\) is strictly negative since \((u-b)A(u)\le0\). This function tends to opposite infinite limits at the two real ends: choose a fixed positive-density subinterval strictly below \(b\) for \(x\to-\infty\), and a fixed negative-density one strictly above \(b\) for \(x\to+\infty\). The other signed part is bounded at the respective end. Thus it has one simple real zero. At that zero, \(F^{(k+1)}(x_k)=\int (u-b)u^k A(u)e^{x_ku}\,du<0\). Hence \(x_{k+1}<x_k\).

Only two finite sign tests at \(x=0\) are needed. For \(j=k+1\), put \(r_m=h_m/b\). The normalized moment \(jF^{(k)}(0)/b^j\) lies in
\[
 \left[1-r_3^j+\sum_{m=4,6,8,10}(r_m^j-r_{m+1}^j),\
       1-r_3^j+\sum_{m=4,6,8,10}(r_m^j-r_{m+1}^j)+r_{12}^j\right],
\]
since \(0\le A\le1\) on \((0,h_{12})\). For \(j=9\), this interval lies in \((0.0104,0.0202)\); for \(j=10\), in \((-0.064,-0.058)\). These enclosures use integer fixed-point arithmetic with outward rounding at scale \(10^{22}\) and the 256-term logarithm enclosure from the earlier note: \(2\sum_{i=0}^{255}y^{2i+1}/(2i+1)\), \(y=(m-1)/(m+1)\), with positive tail less than \(10^{-22}\) for \(m\le12\). Hence the real-zero order gives the sign of every Taylor coefficient of \(F\), and shifting by \(z\) gives the stated signs in \(C\). Equivalently \([z^j]C(z)=(-1)^{j+1}\eta^{(j)}(j)/j!\) follows with the same sign cutoff.

## 2. A gamma law on the two local bands

For \(T>0\) let \(Y\sim\mathrm{Gamma}(k+1,1)\) with density \(g_k\) and distribution function \(P_k\). After multiplying \(F^{(k)}(-T/b)\) by the positive factor \((T/b)^{k+1}/\Gamma(k+1)\), it becomes \(\mathbb E A(bY/T)\), with \(A=0\) above \(H\). Compare this with the full step which is \(+1\) below \(b\) and \(-1\) above \(b\). The functions agree on \((h_5,H)\). Above \(H\) the actual density adds one; below \(h_5\) it subtracts a quantity in \([0,1]\). Thus the normalized function equals
\[
 2P_k(T)-1+\Pr(Y>aT)-L_k(T),\quad
 0\le L_k(T)\le\Pr(Y\le dT),\qquad d=h_5/b.
\]
For \(T=m_k+O(1)\), \(T/k\to1\); more precisely [Berg and Pedersen](https://archive.intlpress.com/site/pub/files/_fulltext/journals/maa/2006/0013/0001/MAA-2006-0013-0001-a004.pdf) give \(m_k=k+2/3+o(1)\). Chernoff's bound from the gamma moment generating function gives \(\Pr(Y\le dT)\le\exp(-k I(d)+o(k))\), where \(I(v)=v-1-\log v\). On the right,
\[
 \Pr(Y>aT)\sim \frac{g_k(aT)}{1-1/a}.
\]
In fact \(g_k(aT+v)/g_k(aT)=(1+v/(aT))^k e^{-v}\) converges to \(e^{-(1-1/a)v}\) and is dominated by a fixed decaying exponential for \(v\ge0\), uniformly in this \(T\)-range. Stirling's formula gives \(\log g_k(aT)=-k I(a)+o(k)\). The same log enclosures as above show \(1.056<a<1.057\) and \(0.928<d<0.930\); \(I(a)<0.057^2/2<0.070^2/2<I(d)\) via integration of \(I'\). Thus \(L_k(T)=o(\Pr(Y>aT))\) uniformly.

Set \(T_k=-b x_k\). First \(T_k=m_k+O(e^{-c k})\) for any fixed \(0<c<I(a)\): on this small comparison interval the steps \(2P_k(T)-1\) have size \(\asymp e^{-ck}/\sqrt k\) at the two ends by Stirling, while the tails are exponentially smaller. At the root the mean value theorem now gives
\[
 m_k-T_k\sim\frac{\Pr(Y>a m_k)}{2g_k(m_k)}
 \sim \frac{a^k e^{-(a-1)m_k}}{2(1-1/a)} .
\]
For this substitution, \(g_k(T)/g_k(m_k)\to1\) and \(g_k(aT)/g_k(am_k)\to1\) whenever \(T-m_k=o(1)\), by the explicit density. Dividing by \(b\) and substituting the median expansion gives the displayed result. Keeping the real band endpoint \(H\) is essential: extending the right negative band to infinity would give the gamma median exactly, with the wrong exponentially small correction.

## Research connections

Cauchy's [blocked-prime reuse observation](https://github.com/eliottcassidy2000/math/commit/95c47c6e54dd6181d13e5e803e705af931c5904f) suggested using the discarded region to produce the first correction instead of declaring it an error of unknown sign. The [recoloring rank decomposition](https://github.com/eliottcassidy2000/math/commit/0f72bf4a2bfc3b42b761e3739b2f368591fafd1a) and earlier [cluster checkpoint](https://github.com/eliottcassidy2000/math/commit/26a614093f5640a5bfa4797e67006c58d4fdfc95) suggested splitting the exact two-band model from the distant bands. The [Pfaffian deformation archive](https://github.com/eliottcassidy2000/math/commit/e10f5a6ab22c9c800599ae6621fad57ebe9c0aa2) likewise suggested distinguishing an identity in the local model from an approximation for the full object.
