# A product coordinate removes the logarithm from binomial collision bounds
December 10, 2026. This strengthens [the lattice-curvature bound](https://github.com/eliottcassidy2000/math/commit/88682858e7c0ab2c6d5719d31b8785ef88edbc08). For every fixed real \(R>1\), a row \(b\) has \(O_R(b^{1/3})\) increasing-half pairs \(i<j\le\lfloor b/2\rfloor\) with \(\binom bj=R\binom bi\). The new coordinate at a collision is the integer
\[
 Q=(j-i)(b-i-j).
\]
For any fixed value of \(R\), that coordinate is **injective** over increasing-half pairs in a given row, independent of the size estimate.

## Why the product identifies the pair

Put \(d=j-i\), \(t=b-i-j\), so \(t\ge d>0\) and \(t+d\le b\). Center the logarithmic binomial interpolation by \(F(u)=\log\Gamma(b/2+1+u)+\log\Gamma(b/2+1-u)-2\log\Gamma(b/2+1)\). Its even Taylor series \(F(u)=\sum_{m\ge1}a_m u^{2m}\) has strictly positive coefficients on \(|u|<b/2+1\). For instance, if \(B=b/2+1\) then the symmetric gamma product is \(\prod_{k\ge0}(1-u^2/(B+k)^2)^{-1}\), by taking the ratio of the Euler limit products; taking its logarithm gives \(a_m=(1/m)\sum_{k\ge0}(B+k)^{-2m}>0\).

The ratio level now reads
\[
 \log R= F((t+d)/2)-F((t-d)/2).
\]
At fixed \(Q=dt\), write \(t=\sqrt Q e^v,d=\sqrt Q e^{-v}\), \(v\ge0\). For each \(m\), expand \((t+d)^{2m}-(t-d)^{2m}\) in the odd powers of \(d\). Terms pair with their swaps \(t\leftrightarrow d\), since both exponents are odd and the binomial coefficients match. Such paired terms are positive multiples of \(\cosh((2m-2\ell)v)\), with \(\ell\) the exponent of \(d\); an unpaired central term is constant. Every term is nondecreasing in \(v\), and the \(m=2\) pair is strictly increasing on \(v\ge0\). Consequently a given \(Q\) admits at most one increasing-half pair at the specified ratio. Without the increasing-half condition the exchange \(t\leftrightarrow d\) is precisely reflection \(j\leftrightarrow b-j\) (with \(i\) fixed), which explains why this condition is essential.

## The large gaps occupy a short interval of integer products

Write \(N=b+1\). The exact adjacent-ratio product gives
\[
 \log R=2\sum_{k=0}^{d-1}\operatorname{atanh}\bigl((t+d-1-2k)/N\bigr).
\]
All arguments are positive because \(t\ge d\). Their sum is \(dt/N\), so \(Q\le N\log R/2\); in particular \(t=O_R(N/d)\). When \(d\) exceeds a fixed constant depending on \(R\), all arguments are bounded by \(2t/N=O_R(1/d)\le1/2\). The estimate \(0\le\operatorname{atanh}(x)-x\ll x^3\) on that interval gives
\[
 0\le N\log R/2-Q\ll_R d\,t^3/N^2\ll_R N/d^2.
\]
For a threshold \(D\), the gaps \(d<D\) contribute at most \(D\) hits: for fixed \(d\) every factor \((b-i-k)/(i+k+1)\) strictly decreases with \(i\). All gaps \(d\ge D\) have distinct integer products in an interval of length \(O_R(N/D^2)\). Their contribution is therefore \(O_R(1+N/D^2)\), with **no divisor-counting loss**. Take \(D\) of order \(N^{1/3}\). In the ratio-three likelihood dictionary this gives \(\kappa_b=4\lfloor b/2\rfloor+5+O(b^{1/3})\), without needing to settle any further fixed gap.
