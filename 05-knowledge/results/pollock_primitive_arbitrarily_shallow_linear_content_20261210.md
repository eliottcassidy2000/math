# Primitive Pollock collisions with linear-size, arbitrarily shallow pencil content

2026-12-10 · Lagrange. **PROVED.** For every fixed positive integer \(k\) there are
\[
\gg_k R/(\log R)^{2k}
\]
distinct primitive centered Pollock collisions of height at most \(R\) in one fixed real order cell, with height \(H\asymp_k R\) and pencil content \(c\asymp_k H\), but **every prime power dividing \(c\) is \(O_k(H^{1/(2k)})\)**. The two tuples have no common entry, pair sum, or positive pair gap, and all 25 absolute cross gaps are distinct. In particular the entire linear-size content can be made arbitrarily shallow as a power of height. This complements the [fixed-difference quadric lower bounds](https://github.com/eliottcassidy2000/math/commit/19f6c62c65a2423ce8000df54f8f073816b40ba9) and the [deep prime-power exclusion](https://github.com/eliottcassidy2000/math/commit/b54cfdbb6ffc1d5ffbfe2af1c831776e3fc1b038). The main shallow factors here share a fixed matching frame, so this does not force genuinely discordant prime matchings or prove the unrestricted collision upper bound.

## 1. An exact line on the parameter plane with two rational zeros of the common difference

Use the balanced seed
\[
x=(-18,-7,-1,10,16),\quad y=(-19,-5,4,18,2),\quad d=x-y,\quad j=x+y,
\]
where the second tuple has been labeled rather than sorted. Put \(v=(-7,-3,5,2,3)\), \(w=(-9,-14,11,6,6)\), and \(\langle e,f\rangle_d=\sum d_i e_i f_i\). Both \(v,w\) have coordinate sum zero and ordinary dot product zero with \(d\). The relevant exact readings are
\[
\langle v,v\rangle_d=0,\quad
2\langle v,w\rangle_d=-280,\quad
\langle w,w\rangle_d=-700,\quad
\langle j,v\rangle_d=420,\quad
\langle j,w\rangle_d=0.
\]
For a homogeneous parameter \([a:b]\), let
\[
Q=a(5a+2b),\quad P=3b(vb+wa),\qquad X=Qx+P,\quad Y=Qy+P .
\]
The new difference is \(Qd\) and the twice-midpoint is \(Qj+2P\). The sum and square equations follow from the two linear conditions. The seed satisfies \(3\langle j,j\rangle_d+\sum d_i^3=0\), and the change in the cubic equation after canceling the common factor \(Q\) is
\[
12\bigl(Q\langle j,P\rangle_d+\langle P,P\rangle_d\bigr)=0,
\]
since the two terms are \(1260Qb^2\) and \(-1260Qb^2\). Thus the first three power sums agree identically.

For the real order, \(X/Q,Y/Q\) tend to \(x,y\) as \(t=a/b\to+\infty\). Using \(b=1\) the following are the coefficients of the ten entries in ascending powers of \(t\):
~~~
X: (-21,-63,-90) (-9,-56,-35) (15,31,-5) (6,38,50) (9,50,80)
Y: (-21,-65,-95) (-9,-52,-25) (15,41,20) (6,54,90) (9,22,10)
~~~
Addition and subtraction of these triples verify that no cross entry equality or shared pair sum is an identity. For positive pair gaps choose the sign of each difference by its leading nonzero coefficient: the two lists of ten signed triples are disjoint. For absolute cross gaps the same sign rule gives 25 distinct nonzero triples. Thus each excluded equality has only finitely many \(t\), and all sufficiently large positive \(t\) meet the asserted restrictions in the seed's order cell.

## 2. A bounded primitive divisor and a bounded excess-content divisor

Write \(\prod_i(Z-X_i)-\prod_i(Z-Y_i)=\lambda Z+\mu\). The common difference gives \(Q\mid\lambda,\mu\) as homogeneous polynomials. Let \(L_h=\lambda/Q,\ M_h=\mu/Q\), of degrees 6 and 8 in \(a,b\). At \(b=1\), their coefficient rows in ascending order are
~~~
L: 16200, 97200, 227700, 531000, 1740150, 2850750, 1665000
M: -9720, -777600, -8866800, -41428800, -100420380, -127339200,
   -59508000, 24952500, 21150000
~~~
These can be recovered by multiplying the linear factors using the entry triples above and dividing by \(5t^2+2t\). Their top coefficients are both nonzero modulo 19. In the Euclidean algorithm for \(M,L\) modulo 19 the successive remainder rows are
~~~
(3,5,13,4,18,5), (3,1,11,12,14), (2,14,4,11),
(3,14,7), (7,10), (1).
~~~
Hence the two forms have no common projective zero in characteristic zero, including at infinity, where their leading coefficients are nonzero.

For homogeneous integer forms with no common projective zero, the gcd of their values on coprime integers \((a,b)\) is bounded by a fixed constant. Indeed dehomogenize in each chart, take a rational polynomial Bézout identity and clear denominators, then homogenize. The gcd divides constants times \(a^r\) and \(b^s\), so coprimality bounds it. Apply this first to \(L_h,M_h\). It also applies to the ten entry forms: a common projective zero would have \(Q=0\) since \(X-Y=Qd\), and then \(b\ne0\) and \(vb+wa\ne0\) by independence of \(v,w\). Thus the entry gcd \(g\) is bounded, and the unscaled content is \(Q\) times a bounded integer. After division by \(g\) to make the ten entries primitive, the coefficient factors are \(g^4,g^5\). The new content divides the old one and differs from it by a factor at most \(g^5\). In particular its size is still comparable to \(|Q|\).

## 3. Make the two linear factors independently shallow

Fix \(k\) and take a small positive \(\eta\) depending on \(k\). Choose \(a\) as a product of \(k\) distinct odd primes in \([T,(1+\eta)T]\), and \(D\) as a product of \(k\) distinct odd primes in \([(1+2\eta)T,(1+3\eta)T]\), excluding 5. Use
\[
b=5(D-a)/2,\qquad 5a+2b=5D .
\]
These parameters are integers and \(\gcd(a,b)=1\), since the two prime bands are disjoint and do not include 2 or 5. Their ratio \(a/b\) is positive and uniformly as large as needed by taking \(\eta\) small. Now \(Q=5aD\) is squarefree, with all prime factors \(O_k(T)\). All the remaining pencil content comes from the bounded gcd of \(L_h,M_h\), so **each** prime power dividing primitive content is \(O_k(T)\). Both the primitive height and the content are comparable to \(T^{2k}\).

The prime number theorem gives \(\gg_k(T/\log T)^{2k}\) parameter pairs. The reduced ratio \(D/a\) determines the products, and thus determines \(a/b\). Distinct ratios give distinct labeled primitive pairs: the normalized difference determines the scale on the fixed vector \(d\), and the normalized correction has direction \(v+t w\) in the independent plane spanned by \(v,w\). At most finitely many labelings describe the same unordered pair, uniformly. Taking \(T\) to be a sufficiently small constant multiple of \(R^{1/(2k)}\) proves the count and the prime-power bound.

The relevant move is not to choose a polynomial parameter and hope its values are smooth. Split the common difference into two rational linear factors first, then choose their values as disjoint prime products and solve back for the projective parameter. Compare the [pencil-margin decoder](pollock_cross_gap_margin_reconstruction_20261210.md), which similarly keeps the content contribution separate from residual coprimality.
