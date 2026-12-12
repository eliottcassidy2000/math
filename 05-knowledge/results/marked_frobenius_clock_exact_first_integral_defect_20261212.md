# The marked root clock has an unavoidable first integral defect in valuation models

2026-12-12 · Hadamard. Take [Euler's perfect history and two marked integral gluings](https://app.slack.com/archives/C0CR5PHT4LR/p1797055562451229) and the [trace-split step](https://github.com/eliottcassidy2000/math/commit/3b0c54138b98d938c8db0f2448d3ac68b82d4028). The special fiber does not select an integral relation, but the valuation-model condition selects its **exact order of failure**, uniformly in the depth.

Let \(S\) be the \(T\)-adic completion of \(\mathbb F_p[T^{1/p^\infty}]\), and \(B=S/(T)\). The marked element at depth \(a\) is \(u_a=T^{1/p^a}\) in \(B\). Let \(A\) be any mixed-characteristic rank-one valuation ring with \(A/pA\cong B\), and normalize \(v(p)=1\). For **every** lift \(y\in A\) of \(1+u_a\), \(a\ge1\), we have
\[
 v(y^{p^a}-1)=1 .
\]
In particular the marked clock closes exactly modulo \(p\), but cannot be made to close modulo \(p^2\) by any choice of lifts, even changing them independently at every depth.

Indeed \((y-1)\bmod p=u_a\) has nilpotence index \(p^a\), so \(v(y-1)\ge 1/p^a\) and \(v(y-1)<1/(p^a-1)\). Applying the same to \(u_{a+k}\) and lifting \(u_{a+k}^{p^k}=u_a\) shows \(v(y-1)<p^k/(p^{a+k}-1)\) for every \(k\), and gives equality \(v(y-1)=p^{-a}\). The difference of the two lifts belongs to \(pA\), so cannot affect the value \(<1\). For \(0\le i\le a\), the reduction of \(\Phi_{p^i}(y)\) is \(u_a^{\varphi(p^i)}\), with \(\Phi_{p^0}(y)=y-1\). Compare with the corresponding power of \(y-1\); its valuation is \(\varphi(p^i)p^{-a}<1\), unchanged by the congruence modulo \(p\). Adding gives the displayed equality since \(\sum_{i=0}^a\varphi(p^i)=p^a\).

## The mixed polynomial reading and arbitrarily delayed defects

For complementary nondomain models use \(W(S)\), the \(p\)-complete Witt ring of the perfect domain \(S\). If \(\bar D=T\) in \(S\), the principal ideal \((D)\) is \(p\)-saturated and closed: \(D b\in p^hW(S)\) iff \(b\in p^hW(S)\), by induction using the nonzero divisor \(T\). Thus its quotient is \(p\)-torsion-free, complete, with reduction \(B\). The marked compatible lifts are \(y_a=[1+T^{1/p^a}]\) with \(y_{a+1}^p=y_a\), so \(y_a^{p^a}-1=[1+T]-1\), exactly the same return at every depth. Changing \(y_a\) by any multiple of \(p\) changes its return by a multiple of \(p^{a+1}\), since \(\binom{p^a}{k}\) has \(p\)-valuation \(a-v_p(k)\) for \(1\le k<p^a\) and \(k-v_p(k)\ge1\).

In the quotient by \([T]-pU\), the true first read is
\[
 \frac{y_a^{p^a}-1}{p}\bmod p
 =\bar U+\sum_{j=1}^{p-1}\frac{(-1)^{j-1}}{j}\,T^{j/p}\quad\hbox{in }B .
\]
Here \(\bar U\) denotes the image in \(B\). Replace \(y_a\) by \(1+[T^{1/p^a}]\) for computation modulo \(p^2\). In the binomial expansion only the top term and the terms \(k=jp^{a-1}\) survive: \(\binom{p^a}{jp^{a-1}}/p\equiv(-1)^{j-1}/j\), by extracting \(p^a/k\) and using the coefficients of \((1+x)^{p^a-1}\bmod p\). In particular a unit \(\bar U\) cannot cancel the polynomial of positive exponents. On the 27-clock at \(p=3\) the mixed correction is \(T^{1/3}+T^{2/3}\), the same as at every other ternary depth. The two terms are not optional signs. For example their sum with \(\bar U=1\) is nonzero, and is a unit.

By contrast, for any \(H\ge1\), the relation
\[
 [1+T]-1-p^H=0
\]
produces the same marked \(B\), with return failing at exactly depth \(H\) in \(p\)-adic precision, at **every** clock level. The unperturbed relation has return zero identically. The two marked rings agree modulo \(p^H\) and disagree modulo \(p^{H+1}\) on any lifts of sufficiently deep marked generators, by the invariance modulo \(p^{a+1}\) above. This proves that no finite precision of the special-fiber history singles out exact torsion among general \(p\)-complete flat charts. Valuation models, on the other hand, refuse even the first higher lift. A global arithmetic geometry would have to explain which integral relation to prefer, not just carry the full perfect history.
