# Consecutive power pivots, Pell matchings, and parity-filtered chords

## 1. One set of mirror addresses, two arithmetic axes

Write \(T=T_n=n(n+1)/2\). The arms of a row are \(m\pm jd\), \(1\le j\le n\), and the unmatched center \(m\) is on the lower side. Each pair has the same sum \(2m\); its product is \(m^2-j^2d^2\). Thus the sum hides position within the matching, while the product deficit recovers the squared arm length. Equivalently \(A^2-G^2=j^2d^2\) for the pair's arithmetic and geometric means.

The linear signed loss is \(2dT-m\); the quadratic loss is \(4mdT-m^2\). Therefore the positive pivots are \(2dT\) and \(4dT\). For squares there is also the zero root, which balances the two signed arms trivially and does not give a positive run. In particular no shift to the odd rail of step 2, or to any nonzero residue mod \(d\), keeps the square balance. The row at \(n=1,d=1\) is \(3^2+4^2=5^2\); the next two are \(10^2+11^2+12^2=13^2+14^2\) and \(21^2+\cdots+24^2=25^2+26^2+27^2\). This classical family is [A059255](https://oeis.org/A059255) and is covered in the broader [consecutive interval study](https://arxiv.org/abs/2508.06598).

There is an actual square-sum matching on the same \(2n\) arms precisely if \(2m=4dn(n+1)\) is square. The least positive integral stride is the squarefree part of \(n(n+1)\); stride 1 never works as two positive consecutive coprime integers cannot both be squares. At stride 2 the criterion becomes \(T_n=s^2\). Put \(u=2n+1\); then \(u^2-8s^2=1\). Multiplying \(u+2s\sqrt2\) by \(1+\sqrt2\) gives \(X+c\sqrt2\) with \(X=u+4s,c=u+2s\), and \(X^2-2c^2=-1\). Hence \(a=(X-1)/2\) and \(a+1\) are consecutive legs and \(a^2+(a+1)^2=c^2\). Conversely each positive consecutive-leg triple gives a Pell solution: divide by \(1+\sqrt2\), obtaining \(u=2c-X>0,\ 2s=X-c>0\). The latter is even because \(X,c\) are odd. The Pell indices \(n=1,8,49,288,\ldots\) yield triples \((3,4,5),(20,21,29),(119,120,169),\ldots\). The first actual square-sum edge is \(6+10=16\), in the marked path \(6,10,15,1\) with edge labels \(16,25,16\) inside the 15-vertex Hamilton path. Alternating reflections about sum labels 16 and 25 translate by \(+9\) or \(-9\), depending on order. This is an address transport, not a Hamilton extension theorem.

## 2. A genuine rigidity theorem for higher powers

Put \(y=m/d>0,\ S_j=\sum_{i=1}^n i^j\), and let \(k\) denote the exponent. The balance is a monic integer polynomial in \(y\):
\[
y^k=2\sum_{2r+1\le k}\binom{k}{2r+1}S_{2r+1}y^{k-2r-1}.
\]
Equivalently \(y=2kT+2\sum_{r\ge1}\binom{k}{2r+1}S_{2r+1}/y^{2r}\), where the sum stops when \(2r+1>k\). The right side is decreasing for \(k\ge3\), so there is exactly one positive root. Rational roots have to be integral. No choice of rational stride and pivot can rescue a noninteger normalized root.

Write \(\delta=y-2kT\) and \(c_k=(k-1)(k-2)/(12k)\). The \(r=1\) term is \(c_k(1+\delta/(2kT))^{-2}\), as \(S_3=T^2\). For \(r\ge2\), \(S_{2r+1}\le n^{2r-2}S_3\le 2^{r-1}T^{r+1}\), so the remaining sum is \(\le k\sum_{r\ge2}T^{1-r}/(2^r(2r+1)!)\le (84/83)k/(480T)\). Consequently \(0<\delta<k/11\) for \(k\ge3\). For \(3\le k\le14\), \(c_k\le13/14\) and even adding the entire higher tail at \(T=1\) stays below 1. Thus no rational positive row of this shape at powers 3 through 14, at any length or rational stride.

More generally \(c_k\) never lands on an integer for \(k\ge3\): its numerator is 2 mod \(k\). Its distance to the nearest integer is at least \(1/(12k)\). Since \(1-(1+z)^{-2}\le2z\) at \(z\ge0\), the \(r=1\) shortfall from \(c_k\) is \(< c_k\delta/(kT)\le k/(132T)\); the higher tail is smaller. In particular \(|\delta-c_k|<k/(132T)\). No rational solution at any exponent \(k\ge3\) if \(T\ge k^2/11\). This leaves only bounded lengths at each higher exponent; it is not an all-exponent exclusion. For cubic and quartic the equations reduce respectively to \(y^3-6Ty^2-2T^2=0,\ y^3-8Ty^2-8T^2=0\), each root strictly between the leading pivot and its successor.

## 3. What the parity generating function physically counts

Put \(P_{r+2}(j)=j+r\binom j2\) for \(r\ge0,j\ge1\). One marked point gives the linear layer; an unordered pair of distinct positions and one indicated layer among \(r\) gives the quartic layer after summation. The two original generating functions are gradings of exactly those same objects:
\[
\sum_{r,j}P_{r+2}(j)x^{r+j-1}=G_1(x),\qquad
\sum_{r,j}P_{r+2}(j)x^{r+2(j-1)}=G_2(x).
\]
The other shallow direction \(2r+j-1\) gives
\[
\frac1{(1-x)^2(1-x^2)}+
\frac{x^3}{(1-x)^3(1-x^2)^2}.
\]
It removes two quartic degrees of parity freedom rather than three: leading coefficients \(1/24,1/192,1/96\) for the three gradings respectively.

An exact circle construction for \(b_m=[x^m]G_2\) uses \(N=m+1\) labeled points and a marked first point. Color the linear order odd/even. Count (i) unordered pairs, repetition allowed, of odd points, plus (ii) crossings of an odd–odd chord with an even–even chord, counted per pair of chords. For points in generic position there is one distinct intersection per pair. Four endpoints make such a crossing exactly when their colors alternate in the linear order. The three inner gaps must each be odd; the two outside slacks are free. The quartic generating function is therefore \(x^3/((1-x)^2(1-x^2)^3)\). The binomial count \(\binom{\lceil N/2\rceil+1}{2}\) of the first term gives the other summand. Thus the factor \(1/8\) comes from three independent gap parities, not three restrictions on vertices, and the marked linear starting point matters for odd \(N\).

Appending an even point gives no new odd pair and \(\binom{k+1}{3}\) new crossings from \(N=2k-1\) to \(2k\). At \(N=2k-2\) to \(2k-1\) one adds \(k\) pair slots and \(\binom{k}{3}\) crossings. The same fact follows in the polygonal table: at fixed width parity shift increments each active layer by \(\binom j2\); summing gives a tetrahedral number. So a degree-four count hides a degree-three difference, literally exposed by appending a vertex of the right color.

## 4. Transfer to earlier work

This is the same address discipline as the [tripling Ferrers board](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/zeckendorf_ferrers_ternary_double_carry_20261208/README.md) and the [square-sum four-rail obstruction](https://github.com/eliottcassidy2000/math/blob/0d00dcfe8a470950526bbd80c3f4fd8693260960/05-knowledge/results/chanpak_vitali_triangle_localization_and_square_sum_four_rail_20261209.md), but at three distinct levels. The two reflected arms give an actual matching only at Pell-compatible strides; the quartic circle count retains the three named gap bits that an ungraded count discards; and an arbitrary assignment of successful chord contacts need not extend to a Hamiltonian path or control a tournament's longer cycle packs. The unexpected common object is a marked pair with a movable address, not an equality of the final scalar counts.
