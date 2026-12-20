# The diamond's small-horizon optimal bit is a threshold

The [large-horizon optimum](https://github.com/eliottcassidy2000/math/blob/94f3bab14b6b24bd5893180d49f3b929a14830a3/research/erdos935-diamond-optimal-one-bit-band-selector.md) excludes a neighborhood of the seam. At small horizon the geometry is different: every leading-order optimum, up to complement and null sets, is a threshold on the distance to the nearer endpoint. The theorem holds even against horizon-dependent, randomized split-only readouts. More generally, the optimal finite register is exactly a scalar mean-square quantizer at leading order.

Use \(S=\min(U,1-U)\in[0,1/2]\). Let \(\nu\) be the law with density proportional to \(1/(2+s(1-s))\), and
\[
 X=\ell(S),\qquad \ell(s)=-11/2+6q+(4-7q)/(2(2+q)),\quad q=s(1-s).
\]
For every \(k\ge2\), if \(Y\) is any readout of \(U\) into at most \(k\) labels (even a randomized one), then uniformly over readouts
\[
 I(T;Y)=\frac{3Z^2}{392}\operatorname{Var}_{\nu}\bigl(\mathbb E[X\mid Y]\bigr)+O(Z^3).
\]
In particular, the best bit maximizes
\[
 \nu(S\le a)\nu(S>a)
  \bigl(\mathbb E[X\mid S>a]-\mathbb E[X\mid S\le a]\bigr)^2
 \quad (0<a<1/2).
\]
A maximizing threshold obeys the centroid equation \(2\ell(a)=\mathbb E[X\mid S\le a]+\mathbb E[X\mid S>a]\). Midpoint quadrature gives an example near \(a=0.18192\) retaining about **77.7%** of the leading full information, coefficient about \(0.0005498\); these decimals are not a uniqueness or global optimality certificate.

## Uniformity even for vanishing buckets

The [small-horizon joint tilt](https://github.com/eliottcassidy2000/math/blob/d1a454bbce97ed233c8506c5d63302b3871d4fad/research/erdos935-diamond-mutual-information-edge-law.md) relative to the independent reference \(\operatorname{Beta}(6,1)\) total and the split reference is \(1+Z[tX-\mathbb E(tX)]+O(Z^2)\), uniformly. Push it through the same readout under both laws; each nonempty reference bucket inherits the identical uniform relative error by conditional averaging, however small its probability. Subtracting the marginal tilts leaves \(Z(t-\mathbb E t)(\mathbb E[X\mid Y]-\mathbb E X)\) in the joint-to-product density ratio. Expanding \(h(x)=x\log x-x+1\) uniformly around 1 gives the stated formula, using \(\operatorname{Var}(t)=3/196\). The side label is independent of \((T,S)\), so it only provides optional randomization for a readout of \(S\).

## Why the cells must be intervals

By total variance, maximizing the coefficient amounts to minimizing \(\mathbb E[(X-\mathbb E[X\mid Y])^2]\). For fixed reconstruction values, assign each score to its nearest value; this does not increase distortion and yields intervals in score. The scores have a continuous, strictly increasing coordinate on the interior, so ties are null and the intervals transfer to \(S\). Minimize over ordered reconstruction values in the compact score range to get a minimizer, then replace each reconstruction value by its cell mean. A minimizing \(k\)-point bank has all \(k\) cells active: any positive-probability interval of this nonatomic score can be split with positive gain. Thus any minimizing readout also has distinct means and must agree with nearest-center assignment except on a null set. For two cells the cut is the midpoint of their means. The result is not a proof that the centroid equation has only one solution.

## A fixed split threshold does not retain its large-horizon advantage

For any fixed \(a\in(0,1/2)\), the bit \(1[S\le a]\) has reference probability \(2a\). The conditional probability estimate in the large-horizon selector note, with selector mass \(M=aZ\), yields \(I(T;1[S\le a])=O_a(\log Z/Z^2)\). Conversely, any fixed bounded band \(A\) of positive rescaled distances gives a strictly positive \(1/Z\) coefficient: its average of \(R(vt)\) is strictly increasing in \(t\). Thus a fixed near-seam threshold is right for the small-horizon optimization, but at the other end even its order of information is wrong. The mark must be rescaled and cut differently. These are exact statements about the limiting pulse model, not about the still-open prime question.
