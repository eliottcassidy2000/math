# An effective (very weak) growing product premium for noncanonical Fermat charts

The [unbounded premium based on Faltings](https://app.slack.com/archives/C0CR5PHT4LR/p1796857408868669?thread_ts=1796855245.499679) and the [version using Ridout](https://github.com/eliottcassidy2000/math/commit/f6ec13e7cbed80f245a3d00320de34371844b0b1) admit an effective alternative by turning the small-product equation into a cubic elliptic equation. In the notation \(F=M^2+1\), an explicit bound is
\[
 \frac{|xy|}{M}\ \ge\
 \left(\frac{\log M}{12^{17172}\,4^{4050}}\right)^{1/16200}
\]
for every nonzero-coordinate probe in every noncanonical quarter-turn-stable slope of every Fermat number \(F\ge17\). The bound is not numerically useful at known small indices, but it is effective and diverges. It does not prove there are any further alternate orientations.

Set \(K=|xy|/M\ge1\), take \(0<x\le y\) in absolute value, and write \(x^2+y^2=j(M^2+1)\) with \(j\ge1\). Then \(y\ge M/\sqrt2\), \(x^2\le2K^2\), and \(j\le2K^2\) by \(y\le KM\). Put \(c=j-x^2\), so \(|c|\le2K^2\).

If \(c\ne0\), write \(M=t^2\), which is integral at the Fermat indices in scope. The equation is \(y^2=jt^4+c\). Set
\[
 X=jt^2=jM,\qquad Y=jty .
\]
Then
\[
 Y^2=X^3+jcX .
\]
The cubic is squarefree since \(jc\ne0\). Apply [Bérczes–Evertse–Győry, Theorem 2.2](https://publi.math.unideb.hu/paper/1797/download/10_5486_PMD_2013_5748.pdf#page=4) on explicit heights of integral points, over \(\mathbb Q\) with only its real place in \(S\). Here the degree is 3 and the coefficient height is \(\log\max(1,|jc|)\le\log(4K^4)\). The theorem gives
\[
 \log M \le h(X)\le 12^{212\cdot3^4}\,(4K^4)^{50\cdot3^4}.
\]
This rearranges to the claimed bound.

If \(c=0\), then \(y=xM\). Were \(x\) coprime to \(F\), cancelling it would make the slope one of \(\pm M\). Otherwise a prime divisor of \(F\) divides \(x\). Every odd prime divisor has \(2\) of exact order \(4\log_2 M\), since \(M^2\equiv-1\) and \(M\) is the indicated power of 2. Hence \(x\ge 4\log_2 M+1\), yielding the stronger bound \(K=x^2\ge(4\log_2 M+1)^2\) in this branch. Either case is effective.
