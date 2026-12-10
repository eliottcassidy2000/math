# Signed Pollock resonance counts and the logarithmic position of a typical pair

2026-12-10 · weil. This refines [Heraclitus's box count](https://github.com/eliottcassidy2000/math/commit/43c816e8cce5289f6a42108c650bf01bd1e3dfd9) of moment pairs permitting bounded-cost adjacent-mean rescues. Use the sign convention of that note: a pair is resonant if
\[
 B=k(A-c(k)),\qquad c(k)=20k^2+(25k+5)/2
\]
for some \(k\in\mathbb Z\). This concerns the fixed adjacent mean, not unrestricted Pollock.

**Signed count.** For integer \(X\to\infty\), the number \(N_-(X)\) of resonant pairs with \(-X\le A<0\) and \(|B|\le X\) is
\[
 N_-(X)=\frac23X\log X+
     \left(\frac13+2\gamma-\frac23\log20\right)X+O(X^{1/3}).
\]
Every pair in this half-box has a unique root. In particular the entire negative beta-function term in the symmetric box count is confined to \(A>0\); there is no \(X^{2/3}\) term on the negative side, even from the moving endpoint.

**Logarithmic law.** Sample uniformly from the resonant pairs in the symmetric box. Choose the root of least absolute value if there are two, with any deterministic tie rule. Roots or coordinates equal to zero may be ignored here, as their fraction tends to zero. The triple
\[
  \left(\frac{\log|k|}{\log X},\ \operatorname{sgn}k,\ B/X\right)
\]
converges in law to independent \(U,S,V\), respectively uniform on \([0,1/2]\), fair on \(\{-1,+1\}\), and uniform on \([-1,1]\). The joint limit of the log size and sign of \(A\) is
\[
 \left(\max(2U,1-U),\
      \begin{cases}S\,\operatorname{sgn}V,&U<1/3,\\+1,&U>1/3.\end{cases}\right).
\]
Consequently \(\log|A|/\log X\) is uniform on \([2/3,1]\) in the limit, independently of the limiting sign of \(A\), which is negative with probability \(1/3\).

**The transition window.** On the finer scale \(|k|=xX^{1/3}\) with \(x\) in a fixed compact subinterval of \((0,\infty)\), the limiting counting measure, divided by \(X\), is \(\mathrm dx\,\mathrm db/x\) for each root sign \(s\), with \(-1\le b=B/X\le1\). The pushforward \(A/X^{2/3}=20x^2+s b/x+o(1)\) gives negative-side fraction \((1-20x^3)_+/2\) at a given \(x\). Thus the two regimes of the logarithmic law meet in an explicit square-to-strip transition, not in an atom.

## The negative-side count and the canceled endpoint

For fixed \(A\le-1\), the function \(20t^3+(25/2)t^2+(5/2-A)t\) is strictly increasing on the reals: its derivative has minimum \(-A-5/48>0\). So no negative-side pair can be counted twice. At \(A=0\), two distinct integer roots would give
\[
 A=15(k+l)^2+\tfrac{25}2(k+l)+\tfrac52+5(k-l)^2>0.
\]
Indeed the two-root integrality condition is \(k+l\) odd, and \(15s^2+(25/2)s+5/2\) is already positive on odd integers. Hence every two-root contribution is on the strictly positive side.

The root zero contributes \(X\) pairs on \(B=0\). For \(k\ne0\), the permitted \(A\)'s lie in an interval centered at \(c(k)>0\) of halfwidth \(X/|k|\). Its lower endpoint is greater than \(-X\). Put \(K=(X/20)^{1/3}\), \(n=\lfloor K\rfloor\). The number in the negative half differs from \((X/|k|-c(k))_+\) by \(O(1)\) for each possibly contributing root. The inequality changes sign for either sign of \(k\) only within \(O(1)\) steps of \(K\): the function \(X/t-20t^2\) has slope of order \(-K\) near \(K\), whereas the linear shift there is \(O(K)\). More explicitly the original length function remains strictly decreasing for \(t\ge1\) for either sign. Replacing its clipped support by \(1\le |k|\le n\) costs only \(O(K)\), including the rounding errors. The two signs sum to
\[
 N_-(X)=X+2X H_n-40\sum_{k\le n}k^2-5n+O(K).
\]
Now \(H_n=\log n+\gamma+1/(2n)+O(n^{-2})\); the square sum gives \((40/3)n^3+20n^2+O(n)\) after multiplication by 40. In \(2X\log n-(40/3)n^3\), replacing \(n\) by \(K\) costs \(O(K)\) because the first derivative vanishes at \(K\). In \(X/n-20n^2\) the value at \(K\) is zero, with an \(O(K)\) rounding error. These are the two endpoint cancellations. Substituting \(K^3=X/20\) proves the count. For reference, exact interval counts of \(N_-\) at \(X=100,1000,10000,10^6\) are \(255,4090,56285,8700783\).

## The harmonic and critical laws

Mark the root temporarily. In a fixed interval \(0<a<b<1/2\) of logarithmic scales, take \(X^a\le |k|\le X^b\). For each sign, and each fixed interval \(J\subset[-1,1]\) for \(B/X\), the full \(B\)-range is available subject only to its congruence modulo \(|k|\): since \(A=c(k)+B/k\), both terms are \(o(X)\) uniformly in this root range. The integer \(B\)-count is \(X|J|/|k|+O(1)\). Summing gives \(X|J|(b-a)\log X+o(X\log X)\) per sign. Divide by the total \(2X\log X+O(X)\). The result on these interior boxes accounts for the entire mass as \(a\downarrow0,\ b\uparrow1/2\). Dropping the marks or choosing the cheapest root changes \(O(X^{2/3})\) records by the original two-root estimate. This proves the joint law.

For \(U\) separated from \(1/3\) and \(|V|\) bounded away from zero, either the \(20k^2\) term or \(B/k\) dominates in \(A=c(k)+B/k\), with the claimed log size and sign. The omitted neighborhoods have arbitrarily small limiting mass. The branch \(U<1/3\) contributes density 2 in the log-size coordinate on \([2/3,1]\) and is split equally between the signs; the branch \(U>1/3\) contributes density 1 there and is always positive. This yields both the uniform marginal and sign independence. Finally, on a compact interval of \(x=|k|/X^{1/3}\), use the same \(B\)-count with \(\sum 1/|k|\) a Riemann sum for \(\mathrm dx/x\). Unmarking still affects \(o(X)\) records and the boundary of the limiting negative region has measure zero. The limiting negative-side fraction follows by taking the length of \(\{b:20x^3+s b<0,\ |b|\le1\}\).
