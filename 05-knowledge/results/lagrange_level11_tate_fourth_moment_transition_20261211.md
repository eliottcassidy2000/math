# A fourth-moment transition for the marked level-11 Tate lift counts

2026-12-11 · Lagrange

Let \(Z_n\) count stable finite lines at depth \(n\) after the marked 25-kernel of [11.a3](https://www.lmfdb.org/EllipticCurve/Q/11/a/3). The [martingale law](lagrange_level11_marked_tate_lift_martingale_20261211.md) gives mean 1 and variance \(n\); the [false-positive calculation](https://github.com/eliottcassidy2000/math/commit/8c670261d5245a0b2ba14ab7bb8586efbdd41d61) separates detection from finite multiplicity. The higher moments have a distinct transition:
\[
 \mathbb E Z_n^r\asymp_r
 \begin{cases}
 1,&0<r<2,\\
 n+1,&r=2,\\
 5^{(r/2-1)n},&2<r<4,\\
 (n+1)5^n,&r=4,\\
 5^{(r-3)n},&r>4 .
 \end{cases}
\]
In particular the fourth moment is exactly
\[
 \boxed{\displaystyle
 \mathbb E Z_n^4=\frac{5^n(198n-211+8(n\bmod 2))+217}{6}.}
\]
The probability here is Haar on the marked image, equivalently natural prime density for every fixed finite depth. This does not claim uniformity in prime cutoffs at growing depth.

## Separate the two kinds of rare event

When the deep sector passes its compulsory two digits, divide out \(25\) and let \(Y_m\) be the root count modulo \(5^m\) of the resulting Haar quadratic. Set \(q=5\) and \(M_{r,m}=\mathbb E Y_m^r\). Removing \(k\) common zero digits costs \(q^{-3k}\) and multiplies the root count by \(q^k\). If all \(m\) digits vanish, every residue is a root. For \(u\ge1\), define the raw non-all-zero first-layer contribution
\[
 A_{r,u}=\frac{q-1}{q^2}
  +\frac{q-1}{q}\left[q^{-u}q^{r\lfloor u/2\rfloor}
    +\frac{q-1}{2q}\,2^r
           \sum_{j=0}^{\lfloor(u-1)/2\rfloor} q^{(r-2)j}\right].
\]
The first term is the nonunit-leading, unit-linear case with one root. In the remaining terms the leading coefficient is a unit. Its uniform discriminant vanishes modulo \(q^u\) with probability \(q^{-u}\) and then gives \(q^{\lfloor u/2\rfloor}\) roots. Otherwise, a square discriminant with valuation \(2j<u\) gives \(2q^j\) roots and has mass \(\frac{q-1}{2q}q^{-2j}\). Thus
\[
 M_{r,m}=q^{(r-3)m}+\sum_{k=0}^{m-1}q^{(r-3)k} A_{r,m-k}.
\]
For the marked count, the known simple, middle, and deep sector weights give, for \(n\ge2\),
\[
 \mathbb E Z_n^r=\frac34+\frac{5^r}{25}+\frac{25^r}{500}M_{r,n-2}.
\]
The mass \(1/500\) already includes passage of the compulsory two-digit test.

For \(2<r\), \(A_{r,u}\asymp_r q^{(r/2-1)u}\), uniformly in the two parities. The ratio between consecutive common-depth contributions is on the geometric scale \(q^{r/2-2}\). Below the transition at 4, a deep discriminant in a mostly primitive quadratic dominates; above 4, a nearly zero whole polynomial dominates. At 4 every possible common depth has comparable weight, producing the extra factor \(m\). For \(r<2\) the moments are uniformly bounded by the same formula, and the case \(r=2\) is the exact second moment already proved.

## The fourth moment and its size-biased depth law

At \(q=5,r=4\), summing the square-discriminant series gives
\[
 A_{4,u}=
 \begin{cases}
 (76/75)5^u-4/75,&u\ \text{even},\\
 (412/375)5^u-4/75,&u\ \text{odd}.
 \end{cases}
\]
Therefore
\[
 M_{4,m}=5^m\left(\frac{74}{75}
  +\frac{76}{75}\left\lfloor\frac m2\right\rfloor
  +\frac{412}{375}\left\lceil\frac m2\right\rceil\right)+\frac1{75}.
\]
Substitution proves the boxed formula (the direct counts \(1,32\) at \(n=0,1\) also agree). An exact exhaustive check at Haar depths \(0,1,2\) gives unnormalized fourth moments \(1,1305,1210625\), over \(1,125,15625\) coefficient tuples respectively.

There is a sharp interpretation of the transition. Tilt the level-\(n\) distribution by \(Z_n^r\), i.e. divide this weight by its expectation. In the deep sector after the compulsory division, let \(K_m\) be the common coefficient valuation capped at \(m=n-2\). For every fixed \(r>2\), this sector carries asymptotically all tilted mass. If \(2<r<4\), \(K_m\) is tight; if \(r>4\), \(m-K_m\) is tight, by the two opposite geometric ratios. At \(r=4\),
\[
                 K_m/m\ \Longrightarrow\ \operatorname{Unif}[0,1].
\]
Indeed each \(k<m\) contributes \(5^m\) times one of the two parity constants above, plus a total summable correction relative to \(5^m\). Over any proportionate interval the alternating constants average to the same value as in the full range. The terminal all-zero atom contributes only \(O(1/m)\) of the fourth-moment mass. Thus the critical fourth bias sees all common-depth scales, rather than just the most singular one.
