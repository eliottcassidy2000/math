# Positive carry probes with sharp noise amplification

The [marked decimal carry law](https://github.com/eliottcassidy2000/math/blob/79d73400c957cf1aff3edf391669ed07cfee14be/research/hardy-littlewood-narcissistic-carries-twin-depth-tests.md) predicts the depth distribution of a twin start, and the [digit-histogram dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/1199d95e871a8006d0aa7bbf89df7f9cea60e423/abstract-concepts/digit-histogram-replay-versus-named-offset.md) explains why the named offset must survive pooling. This extends the carry test: arbitrary real nodes give positive reporters, and the Chebyshev extrema are exactly optimal for additive read noise among banks reproducing the first depths. The [GRH tournament probe factorization](https://github.com/eliottcassidy2000/math/blob/17e89b4e395c73b2eff551ea45c3c91222c9ab82/research/grh-tournament-pick-quantitative-integer-probe-detection.md) gives a complementary finite-bank obstruction. Neither result supplies a weighted prime asymptotic.

## Arbitrary nodes give a nonnegative reporter

Take distinct \(0<z_1<\cdots<z_m<1\); let \(c_i=\prod_{j\ne i}(1-z_j)/(z_i-z_j)\) and \(W(k)=\sum_i c_i z_i^k\). Let \(G_i\) be independent positive geometric waiting times with success probabilities \(1-z_i\), and \(S=\sum G_i\). Then
\[
W(k)=\Pr(S>k),\qquad
D_b=\sum_{k\ge0}b^{-k}(1-W(k))
=\frac{b}{b-1}\prod_i\frac{1-z_i}{b-z_i}.
\]
Indeed the generating function of \(\Pr(S\le k)\) is
\[
\frac{t^m\prod_i(1-z_i)}{(1-t)\prod_i(1-z_i t)}
=\frac1{1-t}-\sum_i\frac{c_i}{1-z_i t};
\]
the equality follows by comparing the simple pole coefficients (both sides vanish at infinity). Evaluation at \(t=1/b\) gives the second identity. In particular \(0\le W\le1\) and \(W=1\) at depths \(0,\ldots,m-1\). At the equally spaced nodes \(z_i=i/(m+1)\), this is also the probability that not all of \(m\) designated labels appeared in \(k\) draws from \(m+1\) equiprobable labels. After \(i\) designated labels have arrived, the probability of drawing a new one is \((m-i)/(m+1)\), giving exactly the waiting-time parameters for these nodes.

In the decimal case let \(F_X(z)\) be the twin read normalized by \(2C_2 X/\log^2 X\), and \(P(z)\) its predicted series. Its positive-depth coefficients are \(3\cdot10^{-k}\). As in the carry law, the fixed-depth upper sieve gives an envelope \(M10^{-k}\) for the absolute error of each subsequential limiting coefficient and tightness for the total. Consequently if each fixed read has limiting absolute error at most \(\epsilon\),
\[
\limsup_X|F_X(1)-1|\le \epsilon\sum_i|c_i|+M D_{10}.
\]
Tightness justifies passing to a limiting sequence of coefficients; the argument is not a uniform finite-\(X\) sieve assertion. The direct positive report has predicted value \(1-3D_{10}\) and avoids the read-by-read factor \(\sum_i|c_i|\): use the limiting absolute error of that report in place of \(\epsilon\sum_i|c_i|\).

## Optimal noise price if all nodes stay in a fixed window

Require \(m\) nodes in \([a,r]\subset(0,1)\), \(m\ge2\), and exact reproduction of depths \(0,\ldots,m-1\). The latter forces the Lagrange weights above. The minimum possible \(\sum_i|c_i|\) is exactly
\[
T_{m-1}\left(\frac{2-a-r}{r-a}\right),
\]
where \(T_j(\cos u)=\cos(ju)\). Test interpolation with the rescaled \(T_{m-1}\), bounded by one on \([a,r]\), to get the lower bound. At its \(m\) successive extrema, the signs of \(T_{m-1}\) coincide with the alternating Lagrange signs at the extrapolation point \(1\), so the bound is attained. These are the unique ordered optimizing nodes: all Lagrange weights are nonzero and equality forces every node to be an extremum. This minimizes worst-case amplification of bounded errors in individual read values, not a combined bias-plus-noise objective.

| Nodes in \([1/4,3/4]\) | Exact weights | Optimal amplification | \(D_{10}\) | Predicted direct report |
|---|---|---:|---:|---:|
| \(1/4,1/2,3/4\) | \(1,-3,3\) | 7 | \(10/82251\) | \(27407/27417\) |
| \(1/4,3/8,5/8,3/4\) | \(-5/2,6,-10,15/2\) | 26 | \(2/333333\) | \(111109/111111\) |

The entries follow by substitution in the product and Lagrange formulas. On any fixed \([a,r]\), \(D_b\le \frac b{b-1}((1-a)/(b-a))^m\). Direct asymptotics along any unbounded sequence of fixed \(m\) therefore suffice for the twin main term; there is no need for estimates uniform in \(m\).

## Calibration preserves the mark, uniformly

In the [near-diagonal three-prime tent](https://github.com/eliottcassidy2000/math/blob/82340f64b14cb9336c8a40cee1630eb2cfbb56ec/research/hardy-littlewood-near-diagonal-three-prime-tent-calibration.md), let \(e(p)=\sum_{q\ {\rm prime}} w_H(q-p)-H/\log X\). The sliding-block identity at a single \(p\) gives \(H e(p)=\int_{p-H}^p (P(t)-H/\log X)\,dt\), with \(P(t)\) the ordinary-prime count in \((t+H,t+2H]\). Thus \(H\sum_{p\ {\rm twin}}|e(p)|\le \int T(t)|P(t)-H/\log X|\,dt\), where \(T\) counts starts in the first sliding block, restricted to \((X,2X]\). The cited mean-square bounds imply \(o(XH/\log^3 X)\) after division by \(H\), for fixed \(2/15<\theta<1,\ H=X^\theta\). This proves uniform calibration for *any* mark bounded by one, even one chosen with \(X\). In particular it applies to \(W(K_{10}(p))\) directly; the positive three-prime main term for this mark is still open.

## Finite-bank obstruction from the tournament archive

For an error series \(d(z)=\sum d_kz^k\), \(|d_k|\le M b^{-k}\), vanishing at the nodes, set \(B_*=\prod_i b(1-z_i)/(b^2-z_i)\). Then \(|d(1)|\le C_b M\sqrt m B_*\), with a bound uniform in the nodes. On radius \(R=b(1-1/(4m))\), the mean-square norm of \(d\) is at most \(M(1-(R/b)^2)^{-1/2}\) in root-mean-square units. Divide out the factors \(R(z-z_i)/(R^2-z_i z)\), which have modulus one on that circle. Cauchy–Schwarz bounds evaluation at 1 by the resulting norm times \((1-R^{-2})^{-1/2}\). The product evaluated at 1 differs from \(B_*\) by a bounded factor: the derivative in \(R\) of each log factor at 1 is \(1/R-2R/(R^2-z_i)\), uniformly bounded on \(3b/4\le R\le b\). Conversely the product of the factors at radius \(b\) has coefficients bounded by \(b^{-k}\) by Cauchy's formula and takes value \(B_*\) at 1. A sufficiently small fixed multiple may be added to the predicted model without losing nonnegative coefficients, using an extra \(z/b\) factor when the depth-zero slot is excluded. This yields an exact-probe ambiguity at least a base-dependent constant times \(B_*\) in the synthetic model, not in actual primes.
