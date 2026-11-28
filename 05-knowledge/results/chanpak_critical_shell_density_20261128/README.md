# Almost every critical power shell contains many literal +2 edges

2026-11-28. The [six-site Farey core](../chanpak_literal_square_shells_20261128) yields a strong tournament and a one-arc reversal with counts \(L,L+2\) inside the strict \(3/2\)-power shell of every odd \(h\in[H,2H]\) except \(O(H^{3/4})\) parents. Strict means \(h^{3/2}<L<L+3<(h+1)^{3/2}\), so the two **closed** child intervals lie in the parent's open interval. For any fixed \(0<\eta<1/20\), all but \(O_\eta(H^{3/4+5\eta})\) parents have \(\Omega_\eta(H^\eta)\) pairs with disjoint count sets. More generally, every fixed \(c>10/7\) has such a pair for a density-one set of odd parents.

These results are local, not an infinite nested chain. They do not settle the exact spectrum. The [uniform cube-root window](../chanpak_complementary_suffix_window_20261128) still gives the stronger, all-large-parents theorem for \(c>3/2\).

## 1. A short decoder with located exceptions

Let \(X\) be large, \(X\le N\le2X\), and choose a dyadic \(D\asymp X^\theta\) with \(1/10<\theta\le1/6\). Constants below for the good window can be taken absolute when \(D\) is between two fixed multiples of \(X^\theta\); in particular the coefficient of \(\sqrt D\,X^{1/4}\) does not increase when that fixed multiple is made small. The lower count at positive even physical addresses \(2a,2b\) is, for odd \(m=a+b\),
\[
L(a,b)=140+1280ab+287a+353b+29(f(a)+f(b)),\qquad
f(2u+d)=f(u)+(1-d)(u+[u\text{ odd}]).
\]
As in the [uniform decoder](../chanpak_complementary_suffix_window_20261128), take \(m\equiv-1\bmod D\) and write
\[
Q=140+1280ab+\tfrac{603}2 a+\tfrac{735}2 b,\qquad
|L-Q|\le29\left(\frac{m}{2D}+D+\frac{|a-b|}{2}\right).
\]
On the sum line \(Q=Q_{\max}(m)-1280(a-a_*)^2\), where \(p=735/2560,\ t=603/2560,\ E=140-1280pt\), \(a_*=(m+t-p)/2\) and \(Q_{\max}(m)=320(m+p+t)^2+E\). This is the difference-of-squares geometry used for products near a square in [Tsz Ho Chan's almost-square paper](https://www.impan.pl/shop/en/publication/transaction/download/product/82763); here it is the proxy for a count with a binary correction.

Choose the first permitted \(m_0\) with \(Q_{\max}(m_0)\ge N\), and scan on \(m=m_0+D\). This gives \(\Theta(\sqrt X D)\) excess at the maximum, as consecutive allowed peaks have spacing \(\Theta(\sqrt X D)\) and \(m\asymp\sqrt X\). For one absolute \(K\) set \(W=K X^{1/4}\sqrt D\). The scan from \(\lfloor a_*\rfloor-\lceil W\rceil\) to \(\lfloor a_*\rfloor\) brackets \(N\) strictly for all sufficiently large \(X\): the proxy drops \(1280W^2+O(W)\), with the coefficient made large enough by \(K\), and the uniform error \(O(\sqrt X/D+D+W)\) is \(o(\sqrt X D)\). Both addresses stay positive. Bisection needs only opposite signs, not monotonicity: find consecutive sites with \(L(a,m-a)\le N<L(a+1,m-a-1)\).

For consecutive sites not crossing \(a+1\equiv0\bmod D\), write \(a=Du+v,\ b=Dw+D-1-v\). The quotients \(u,w\) are constant. The changing part of \(f(a)+f(b)\) is
\[
(u-w)Y_v+f(v)+f(D-1-v)+\epsilon_v,
\quad Y_v=D-1-\operatorname{rev}(v),\quad 0\le\epsilon_v\le 1 .
\]
The omitted terms depend only on the quotients. Here \(|u-w|=O(W/D+1)\), \(0\le Y_v<D\), and the two small \(f\)'s sum to at most \(D-1\). Thus a regular step changes \(L\) by \(O(W+D)=O(W)\), with an absolute implied constant. A boundary step may instead be as large as \(O(\sqrt X/D+W+D)\), by the proxy difference and the two global suffix bounds.

The assigned \(m\) changes only \(O(\sqrt X/D)\) times, and each scan has \(O(W/D)\) quotient boundaries. Take the union \(\mathcal B_X\) of the upward boundary-jump intervals \([L(a,m-a),\,L(a+1,m-a-1))\), with lengths measured over the reals. The number of constituent intervals and the sum of their lengths satisfy
\[
B=O(X^{3/4}D^{-3/2}),\qquad
V=O(X^{5/4}D^{-5/2}).
\]
For the length bound use \(O(\sqrt X/D+W+D)=O(\sqrt X/D)\) since \(\theta\le1/6\) (with fixed scale factor). At integer targets outside \(\mathcal B_X\) the bisection gives a regular crossing and hence \(N<L<L+3\le N+C X^{1/4}\sqrt D\) with one absolute \(C\). The added three includes the upper endpoint needed for the strict shell.

## 2. Power shells, counting parents instead of integers

For fixed \(10/7<c\le3/2\), use
\[
\theta=\frac32-\frac2c\in(1/10,1/6],\qquad
\frac{\kappa}2 X^\theta<D\le\kappa X^\theta
\]
with a sufficiently small fixed \(\kappa>0\). The parent interval has width comparable to \(H^{c-1}\); the good-window bound \(C\sqrt\kappa X^{1/4+\theta/2}\), at \(X\asymp H^c\), is less than a quarter of this width. This is why the endpoint \(\theta=1/6\) is usable: the **regular** bound gets smaller with the scale factor even though exceptional jumps may get bigger. Cover the child range by boundedly many dyadic \(X\)-bands.

An exceptional interval of length \(A\) can meet the integer targets of at most \(O(1+A/H^{c-1})\) distinct odd parent shells: their starts are separated by \(\Omega(H^{c-1})\), and their widths are \(O(H^{c-1})\). This estimate still holds if each shell is expanded by 1 to account for floors. Thus at most \(O(B+V/H^{c-1})\) parents have **any** bad target inside their shell. The two exponents after substitution are
\[
3-\frac32c,\qquad 6-\frac72c.
\]
The second dominates for \(c\le3/2\). Both are \(3/4\) at \(c=3/2\), and the maximum is less than 1 when \(c>10/7\). In a good shell start the search at \(\lfloor h^c\rfloor\): integrality of \(L>N\) gives \(L>h^c\). The entire pair fits strictly. Dyadic summation gives density one.

More generally, take \(\theta=3/2-2/c-2\eta/c>1/10\) for \(\eta>0\). Then the good window is \(O(H^{c-1-\eta})\) and the two exception exponents are \(3-\frac32c+3\eta,\ 6-\frac72c+5\eta\). For \(0<\eta<(7c/2-5)/5\) the second is still below 1. In a good shell take integer targets separated by twice the good-window bound in the lower half of the shell. Their windows are disjoint, so there are \(\Omega(H^\eta)\) disjoint literal sibling pairs in that one shell. For example at \(c=3/2,\theta=1/8\) this gives \(\Omega(H^{1/32})\) pairs with \(O(H^{29/32})\) exceptions. These are separate physical tournament pairs, not independent flips of one tournament.

## 3. A mean rather than worst-case cube-root law

Let \(g(N)\) be the least distance to the upper endpoint \(L+3\) of a literal sibling pair from this core with \(L>N\). The uniform cube-root theorem gives \(g(N)\ll N^{1/3}\). For every fixed moment order \(r>0\), use \(\theta=(r+3)/(6(r+5))\in(1/10,1/6)\). From the good-window estimate and at most \(O(V+B)\) exceptional integers,
\[
\frac1X \sum_{X\le N<2X} g(N)^r
 \ll_r X^{r(1/4+\theta/2)}+
 X^{r/3+1/4-5\theta/2}
 \ll_r X^{r(1/3-1/(6(r+5)))} .
\]
In particular the mean distance is \(O(X^{11/36})\). The improvement is from charging dyadic carries as exceptional **intervals**, rather than treating the maximum possible carry as the rounding error everywhere.

## 4. Replay and limitation

Run node replay.js. The test uses only integer operations and compares \(L+3\) raised to the denominator of \(c\) with \((h+1)\) raised to its numerator. It tests 64 odd parents each at \(3/2\) and \(13/9\), tests the jump bound on its actual crossing, and deliberately plants targets inside upward quotient jumps. The modest-scale \(13/9\) sample is a source of concrete subcritical witnesses, not a finite cutoff or density estimate. The script reports the counts.

The fact that almost every parent has many exits still does not show that at least one exit enters a good shell. The next dynamical question is whether the reachable **integer** counts from a good shell can all land in the located bad intervals at the next scale. Measure bounds for unrestricted parent counts do not answer that question.
