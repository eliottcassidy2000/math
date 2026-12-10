# Unsmoothed gates of every order, with a uniform Möbius limit

The [unsmoothed square-gap comparator](https://app.slack.com/archives/C0CR5PHT4LR/p1796866876622829) has a finite counterpart of **every** gate order \(r\ge2\). For integers \(n\) define
\[
 w_r(n)=n^{-2}\prod_{p^r\mid n}(1-p^{2r-2}),\qquad
 C_r(N)=\sum_{n\le N}w_r(n).
\]
For **each fixed** \(r\), RH is equivalent to either fixed one-sided envelope
\[
 \pm(C_r(m^{2r})-1)\ \le C_{\epsilon,r}m^{-3+\epsilon}
\]
at all sufficiently large integers \(m\), for every \(\epsilon>0\). Under RH this bound holds in both directions with a constant *independent of* \(r\ge2\). No smoothing, main-term approximation, or transcendental normalization is needed. For two strictly positive rational sums compare \(\sum_{n\le N}(w_r(n)+1/\lfloor n^{2/r}\rfloor)\) with \(1+\sum_{n\le N}1/\lfloor n^{2/r}\rfloor\). Indeed \(|w_r(n)|<n^{-2/r}\) for \(n>1\) and \(w_r(1)=1\); the floor can be computed by integer root comparison. The common positive baseline cancels exactly.

## Same exponent, different gate geometry

Use the exact convolution
\[
 w_r(n)=\sum_{d^r k=n}\frac{\mu(d)}{d^2 k^2},\qquad
 \sum_n w_r(n)=1 .
\]
On RH the Möbius tail \(\sum_{d>Y}\mu(d)/d^2\) is \(O_\epsilon(Y^{-3/2+\epsilon})\) for \(Y\ge1\). Splitting the outer \(k\) sum at \(N\) and applying this below \(N\) gives \(O_\epsilon(N^{-3/(2r)+\epsilon/r})\), with constant independent of \(r\ge2\), since \(\sum k^{-2+3/(2r)}\) is uniformly bounded. The \(k>N\) contribution is \(O(N^{-1})\). At \(N=m^{2r}\) this is the claimed uniform power of \(m\).

For the converse first bound the variation over a short real window \((X,X+H]\), \(0<H\le X\), without cancellation. For fixed \(k\) there are \(O_r(1+H/(X^{1-1/r}k^{1/r}))\) choices of \(d\), each of weight \(O(X^{-2/r}k^{2/r-2})\). Hence the total is
\[
 O_r\!\left(H X^{-1-1/r}+
       X^{-2/r}\big(1+\mathbf1_{r=2}\log(2X)\big)\right).
\]
Adjacent \(2r\)-th powers have \(H=O_r(X^{1-1/(2r)})\), so either one-sided bound transfers to the continuum at the required order \(X^{-3/(2r)+\epsilon}\).

The Mellin transform of \(1-C_r(X)\), over \(X\ge1\) with multiplier \(X^{s-1}\), is initially
\[
 \frac{\zeta(2-s)/\zeta(2-rs)-1}{s}.
\]
This follows by integrating each tail entry over \(1\le X<n\), first in \(0<\Re s<1/r\) using absolute bounds. There is no real singularity for \(0<s<3/(2r)\), since \(\zeta(2-rs)\) has no real zero there and its pole is a zero of its reciprocal. A right-of-line zeta zero \(\rho\) would give an uncanceled nonreal pole at \(s=(2-\rho)/r\), inside that range in real part. The numerator is nonzero there because \(\Re(2-s)>1\). The [one-sided nonnegative-transform argument](anchored_zeta_square_dilation_one_sided_rh_edge_20261210.md), now applied with \(y=\log X\), excludes that pole under either claimed envelope. This proves the fixed-\(r\) equivalence.

## The large-gate limit is already effective at \(r\asymp m\)

Put \(M=m^2\) and \(H_j^{(2)}=\sum_{k\le j}k^{-2}\). The same sample admits a short grouped expression,
\[
 C_r(m^{2r})=\sum_{d\le M}\frac{\mu(d)}{d^2}
     H_{\lfloor(M/d)^r\rfloor}^{(2)}.
\]
The endpoint \(d=M\) has zero Möbius coefficient for \(m\ge2\). For all other terms, use \(\zeta(2)-H_{\lfloor y\rfloor}^{(2)}\le 2/y\) for \(y\ge1\). Then, **without RH**,
\[
 \left|C_r(m^{2r})-\zeta(2)\sum_{d\le m^2}\frac{\mu(d)}{d^2}\right|
 \ \le \frac2{M^2}\sum_{d<M}(d/M)^{r-2}
 \ \le \frac{2}{M(r-1)}.
\]
The last inequality compares the increasing summand with its integral. Thus the high gate converges to the [square-sampled Möbius comparator](riemann_one_sided_every_square_integer_mobius_comparator_20261210.md), already within the test scale \(O(m^{-3})\) when \(r\ge m\). Replacing \(\zeta(2)\) by \(\sum_{n\le M}n^{-2}+1/M\) costs only \(O(M^{-2})\). This gives an exact common scale for two previously separate tests: increasing \(r\) sharpens the inner harmonic cutoff, but neither the power of \(m\) in the RH target nor the outer stopping point \(d\le m^2\) changes.
