# No prime-power diagonal multiplier in any simplex dimension at least two
December 10, 2026. This extends [Shannon's tetrahedral CRT argument](https://github.com/eliottcassidy2000/math/commit/91529b6b18cdfb2e409b0bc83ccac566bb87a4b8) to all simplex dimensions, using the [rational-slope separation](https://github.com/eliottcassidy2000/math/commit/16008053e784ff15d7c69ed995c87982396b9bfe) and [local forcing principle](solid_cube_multiplier_forcing_prime_obstruction_20261210.md).

Let \(d\ge2\), \(q\ge2\) and \(A,B\ge d\) be integers. If
\[
 \binom{A}{d}=q^d\binom{B}{d},
\]
then \(A<q^d\), and for every \(p\mid q\), writing \(a_p=v_p(q)\), there is some \(j_p\in\{0,\dots,d-1\}\) with
\[
 A\equiv j_p\pmod {p^{d a_p+v_p(d)}}.
\]
In particular **no prime-power \(q\)** is possible, for any \(d\ge2\). The same theorem bounds the mixed-prime search by \(d^{\omega(q)}\) candidate integers \(A\), rather than requiring a scan to order \(q^2\).

## The index size bound, uniform in the dimension

Put \(c=(d-1)/2,\ x=A-c,\ y=B-c\). Let \(s_j=c-j\) for \(0\le j<d\). These shifts are symmetric, of mean zero and mean square \(V=(d^2-1)/12\). Write \(H(x)\) for the geometric mean of the \(d\) positive values \(x+s_j\). The equation reads \(H(x)=qH(y)\). Also \(H(x)\le x\), and \(H(x)/x\) is strictly increasing: paired factors are \(1-s_j^2/x^2\), increasing with \(x>c\). Since \(x>y\), this gives \(x<qy\).

The same shifts give a lower bound via their harmonic mean. By symmetry,
\[
 \frac1d\sum_j\frac1{y+s_j}
 =\frac1d\sum_j\frac{y}{y^2-s_j^2}
 \le \frac1y\left(1+\frac{V}{y^2-c^2}\right).
\]
Taking reciprocals and using \(H\ge\) harmonic mean gives \(H(y)\ge y-V/(y-c)\). It follows that
\[
 0<qy-x\le \frac{qV}{y-c}.
\]
The left-hand side is at least \(1/2\) always, and at least 1 when \(d\) is odd. Consequently
\[
 A<2Vq^2+c(q+1)
\]
for every \(d\), with \(2V\) replaceable by \(V\) for odd \(d\). At \(d=2\) the general bound is \(A<q^2/2+(q+1)/2<q^2\) for \(q\ge2\). At \(d=3\) the sharper bound is \(A<(2/3)q^2+q+1<q^3\) for \(q\ge2\). For \(d\ge4\), divide by \(q^2\); the right side is at most
\[
 P(d)=(d^2-1)/6+3(d-1)/8 < 2^{d-2}\le q^{d-2}.
\]
The strict bound on \(P\) holds at \(d=4\) and persists because \(P(d+1)<2P(d)\) there and thereafter. This proves \(A<q^d\).

## The largest local slot and the exact CRT search

For each \(p\mid q\), choose a most divisible term \(A-j_p\) in the product of \(d\) consecutive factors for \(\binom A d\). For each other term \(A-j\), its \(p\)-valuation is at most \(v_p(j-j_p)\), by subtracting two terms one of which has maximal valuation. Thus the sum of the other valuations is at most
\[
 v_p(j_p!(d-1-j_p)!)\le v_p((d-1)!).
\]
The whole product has valuation at least \(d a_p+v_p(d!)\); keeping the input term also gives the stronger lower bound with \(v_p(\binom B d)\) added. Subtract the bound for the other slots to obtain the claimed congruence. If \(q=p^{a_p}\), the positive term \(A-j_p\) must be at least \(p^{d a_p+v_p(d)}\ge q^d\), a contradiction.

For a general \(q\), assign one of the \(d\) slots to each distinct prime divisor. CRT yields one class modulo \(q^d\prod_{p\mid q}p^{v_p(d)}\), so the archimedean interval contains at most one representative. For each representative, test divisibility of \(\binom A d\) by \(q^d\) and invert the strictly increasing simplex sequence to test the only possible \(B\). This is an exact general recipe, not a claim that all mixed \(q\) are impossible. The mixed exception \(\binom92=6^2\binom22=36\) shows that the prime-power hypothesis cannot simply be removed in dimension two. It distinguishes the centered facet slots of simplices from the monomial family \(n^d\), where \(q^d\) is always allowed.
