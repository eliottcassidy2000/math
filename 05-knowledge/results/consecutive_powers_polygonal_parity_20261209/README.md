# Consecutive powers: from a polygonal parity boundary to multiplicand pairs

This joins the [summand/multiplicand growth work](../summand_multiplicand_growth_20261111/README.md) to the shifted polygonal diagonals and the [square-sum edge budget](../ternary_ferrers_square_sum_splice_20261209/README.md). The equal-square adjacent split with one extra term is Dostor's classical identity, and the general unit-stride discriminant is already present in [Gurvich–Naumova, §§2 and 6](https://arxiv.org/html/2508.06598v1#S6). Here the new synthesis is the exact stride/diagonal difference, the divisor-pair inverse test (finite without a length cap for each positive imbalance), and the integer-versus-odd-rail distinctions. No literature priority is asserted.

## 1. One extra term: the pivot is a product, not a free translation

For a positive progression of step \(d\), compare \(m-nd,\ldots,m\) with \(m+d,\ldots,m+nd\). In the first-power identity the extra \(m\) must pay for the pairwise differences \(2jd\); for squares it must pay for the products \((m+jd)^2-(m-jd)^2=4mjd\). Put \(P=n(n+1)\). Thus
\[
 \begin{array}{c|c|c}
 &\text{pivot }m&\text{common sum}\\ \hline
 \text{first powers}&dP&dP(2n+1)/2\\
 \text{squares}&2dP&d^2P(2n+1)(12P+1)/6 .
 \end{array}
\]
The classical \(d=1\) common square sums are [A059255](https://oeis.org/A059255). At \(d=2\) the linear sums double and the square sums quadruple. In row 2 the first-power right side is indeed \(14+16=30\). There is **no genuine shift onto the odd rail at \(d=2\)** here: the pivot and every base are forced to be even.

In fact this no-shift conclusion is true for every positive integer power \(k\) if a one-extra-term identity exists at all. On writing \(x=m/d\), cancellation gives the monic integer polynomial
\[
 x^k=2\sum_{\substack{j\le k\\j\ {\rm odd}}}\binom{k}{j} x^{k-j}\sum_{i=1}^n i^j.
\]
An integral progression has rational \(x\); the rational-root theorem forces \(x\in\mathbb Z\). Moreover powers \(3\le k\le14\) have **no** such positive identity, at any stride: put \(\delta=x-kP\). The \(j=1\) term gives \(x>kP\) and
\[
 0<\delta\le
 \frac1{2k^2}\sum_{\substack{3\le j\le k\\j\ {\rm odd}}}\binom{k}{j}(2k)^{3-j}<1.
\]
Here use \(\sum i^j\le n^{j-3}\sum i^3=n^{j-3}P^2/4\) and \(n/P\le1/2\). The bound increases in \(k\) through 14, where it is less than \(0.936\). For every fixed \(k\ge3\), the same estimate and the exact \(j=3\) term give
\[
 \delta=\frac{(k-1)(k-2)}{12k}+O_k(n^{-2}).
\]
The limit is not integral: otherwise \(k\mid(k-1)(k-2)\), impossible since \(k\ge3\). So there are only finitely many possible lengths for each fixed higher power. No uniform theorem in \(k\) beyond the bound above is claimed.

## 2. The exact graded polygonal array

Write the row/column entry as \(j+1+t\binom{j+1}{2}\) with \(j=n-1\ge0,\ t=s-2\ge0\). Its bivariate series, with variables \(u^t v^j\), is
\[
 \frac1{(1-u)(1-v)^2}+\frac{uv}{(1-u)^2(1-v)^3}.
\]
Set \(u=x,v=x^d\). The resulting coefficient sequence counts tagged weighted weak compositions: three slots of weights \(1,d,d\), or five slots of weights \(1,1,d,d,d\) after a shift \(d+1\). This gives the two generating functions from the question at \(d=1,2\), indexing from \(x^0\). Its leading quartic coefficient is \(1/(24d^3)\); the factor 8 is specifically the cost of making three slots step by two. Scaling the *values* of the identities by two and dilating one *grading axis* of this array are different operations.

If \(a_d(M)\) is the coefficient of \(x^M\), an exact residue formula is
\[
 a_d(dn+r)=\binom{n+2}{2}+r\binom{n+2}{3}+d\binom{n+2}{4},
 \qquad 0\le r<d.
\]
This follows by summing \(j+1+[d(n-j)+r]\binom{j+1}{2}\) over \(0\le j\le n\). The difference across adjacent residue columns is \(\binom{n+2}{3}\), and its backward row difference is \(T_n=\binom{n+1}{2}\). Thus the mixed difference recovers the first-power pivot as \(2dT_n\) and the square pivot as \(4dT_n\). At \(d=2\) this is exactly the difference of the two interleaved quartic rails, followed by one row difference. The bare agreement of early numbers was a shadow of that identity.

For the unshifted [A055795](https://oeis.org/A055795) row \(f(n)=\binom{n+1}{2}+\binom{n+1}{4}\), the early repunit match has a different exact explanation:
\[
 2^n-1-f(n)=\binom{n+1}{6}+\binom{n+1}{8}+\cdots .
\]
The repunit counts all nonempty even subsets; the quartic retains only sizes 2 and 4. The first dropped term is 1 at row 5, and the next is 7 at row 6, literally \(63-56=7\). This is a clean microcosm cutoff of a truncation, not a derivation of a Chan–Pak gap.

## 3. Changing the imbalance: an exact summand-to-multiplicand inverse

Take adjacent blocks of lengths \(p>q\) from an increasing, everywhere positive progression of step \(d\), put \(r=p-q\), and let \(X\) be the midpoint of the entire progression. The signed zeroth, first and second moments in centered label-index units are
\[
 r,\qquad -pq,\qquad r(r^2-1)/12.
\]
For the last identity the centered means within the two blocks are \(-q/2\) and \(p/2\), and the within-block centered sums are \(p(p^2-1)/12,\ q(q^2-1)/12\). The cancellation leaves a second moment depending only on \(r\), not \(p+q\). Thus square equality is
\[
 rX^2-2pq\,dX+r(r^2-1)d^2/12=0 .
\]
Write \(P=pq\), \(D_r=r^2(r^2-1)/12\), and \(V^2=P^2-D_r\). For \(r>1\) the **additive** balance is a **multiplicand** edge:
\[
 (P-V)(P+V)=D_r,\qquad
 \frac{a}{d}=\frac{P+V}{r}-\frac{p+q-1}{2},
\]
where \(a\) is the first base. The minus root cannot give an entirely positive progression, since \((P-V)/r\le \sqrt{D_r}/r=\sqrt{(r^2-1)/12}<(p+q-1)/2\). To invert at fixed \(r\), take all factor pairs of \(D_r\) with matching parity, form \(P\), and check \(P=q(q+r)\) and the denominator and positivity of \(a/d\). This is exhaustive, with **no arbitrary search limit on \(q\)**. It proves that any fixed imbalance \(r>1\) has only finitely many normalized shapes, whereas \(r=1\) allows every \(q\).

Exact divisor-pair replay:

* The first positive normalized solution beyond \(r=1\) is \(r=9,\ p=17,\ q=8\), and already uses step 1: \(18^2+\cdots+34^2=35^2+\cdots+42^2=11,900\). This agrees with [the unit-step table](https://arxiv.org/html/2508.06598v1#S6).
* A genuinely all-odd step-two progression has \(r\equiv0\bmod8\), since every odd square is \(1\bmod8\). In the exact scan the smallest positive imbalance is **288**: \(p=863,\ q=575\), with odd ranges \(5451,\ldots,7175\) and \(7177,\ldots,8325\) and common sum \(34,608,220,175\). The factor endpoints are \(P-V=578,\ P+V=991872\). It is striking that 288 is also an endpoint of the preceding 2024-label square-sum splice, but the factor test does not derive that coincidence.

### Two infinite Pell rails once the imbalance can change

Fix \(p=2r,q=r\). The condition becomes \(12h^2-47r^2=1\) and the first base at unit stride is \(h+(r+1)/2\). Starting from \((r,h)=(1,2)\), multiplication by the unit \(95+8\sqrt{141}\) on \(6h+r\sqrt{141}\) gives
\[
 (r,h)\mapsto(95r+48h,\ 188r+95h).
\]
Every \(r\) stays odd and \(h\) stays even. The next solution is \((191,378)\), with consecutive ranges \(474,\ldots,855\) and \(856,\ldots,1046\). Thus the initial \(3,4,5\) split is also the beginning of an exact different-length Pell family.

There are infinitely many genuine all-odd rails as well. One seed uses \(q=101u,\ p=165u,\ r=64u\), \(u=8\), starting at 6195 with step 2. Put \(K=16665,\ R=64\), and \(V=uh\), so \(X/d=(Ku+h)/R\) and the discriminant equation is
\[
 (6h)^2-(36K^2-3R^4)u^2=3R^2.
\]
The coefficient is \(9,947,668,452\), nonsquare; \((6h,u)=(797904,8)\) is the seed, with \(Ku+h\) divisible by \(R\). Take a positive norm-one Pell unit and raise it to a positive power whose integral multiplication matrix is identity mod \(6R\). Such a power exists by invertibility on the finite residue ring. Its orbit preserves \(u,h\bmod R\) and thus the integral midpoint \(X/d\). The total block length \(266u\) is even, so the first base divided by the stride is then half-integral; choosing \(d=2\) makes every term odd. The positive seed grows indefinitely, and \(K/R>133\) ensures positivity along the orbit. This holds the ratio of block lengths fixed but changes the imbalance, in contrast to the finite divisor fibre at fixed \(r\).

The tournament analogy now has a specific constraint: one unit of imbalance has a free additive coordinate; forcing a richer overlap can turn that coordinate into a multiplicative selection problem. A diagonal coefficient, a factor pair, and two compatible contacts are different kinds of evidence about an absolute target. None alone implies a Chan–Pak selector.

Run [the exact divisor/diagonal replay](replay.js).
