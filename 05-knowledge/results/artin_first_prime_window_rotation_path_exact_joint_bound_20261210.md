# The first prime comb is a finite weighted rotation graph

The [individual prime-shift radius bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796867992773519) can be replaced by an exact **joint** arithmetic operator through window length \(\log 5\). The only shifts then are \(\log2,\log3,2\log2\). The first two are opposite orientations of one rotation on the circle of length \(\log6\); the prime-square term places a chord only where two successive \(2\)-edges occur. The finite component structure gives, for example, a strict unconditional Weil gap for the odd quadratic character of conductor 23 at \(T=\log5\).

Use the normalization with symbol \(\Re(\Lambda'/\Lambda)\) (half the Gram normalization). Let \(b_2,b_3,b_4\) be the prime-power weights, including \((p^k)^{-1/2}\). The arithmetic term is \(\Re\sum b_n\langle S_{\log n}f,f\rangle\), with \(f\) zero-extended outside \([0,T]\).

## Exact decomposition of the first prime graph

Write \(u=\log2,\ v=\log3,\ W=u+v\). On the circle of circumference \(W\), rotation by \(u\) joins retained points in the interval \([0,T]\) either by \(+u\) (no wrap) or by \(-v\) (a wrap). These are precisely the two undirected prime edges of length \(u,v\). Since \(u/W\) is irrational and the complementary arc is open and nonempty, each maximal retained run has bounded length: finitely many translates of the open gap cover the circle by minimality and compactness. Partition by entrance points (predecessor outside), then by the finite run word. Rotations preserve Lebesgue measure, so this identifies the operator with a direct integral of the finite weighted adjacency matrices of those runs. The \(2u\)-shift, when present, always has its midpoint in the retained interval, so it adds exactly the distance-two chord of a consecutive \(\mathtt{22}\). This is a genuine graph step rather than an independent numerical radius bound for each shift.

At \(T=\log4\) the maximum word is \(\mathtt{232}\), with all shorter components subpaths. The \(4\)-shift is zero at that endpoint. Therefore the joint numerical bound is exactly
\[
 \frac{|b_3|+\sqrt{|b_3|^2+4|b_2|^2}}4.
\]
The path phases can be removed by a diagonal gauge, and the word occurs on positive measure. This is strictly below \((|b_2|+|b_3|)/2\) when both weights are nonzero.

At \(T=\log5\) use the exponential coordinate \(z=e^x\in[1,6)\). The rotation is \(z\mapsto2z\) for \(z<3\), and \(z\mapsto z/3\) otherwise. The retained interval is \([1,5]\) and the entrances are \(5/3<z<2\). Directly multiplying by 2 or dividing by 3 gives the exact word list (endpoints do not affect the integral):
\[
 \begin{array}{c|c}
 \text{entrance interval}&\text{word before exit}\\ \hline
 (5/3,27/16)&\mathtt{232232}\\
 (27/16,15/8)&\mathtt{23223232232}\\
 (15/8,2)&\mathtt{232}
 \end{array}
\]
For a replay, in a run prefix let \(c\) be the product of its factors \(2\) and \(1/3\). The entrance subinterval splits at \(5/(2c)\) and \(3/c\); below the former continue with 2, between them exit, above the latter continue with 3. This uses only rational interval arithmetic. Both shorter graphs are leading principal subgraphs of the 12-vertex graph from the longest word, with each \(\mathtt{22}\) chord kept. Therefore its upper spectral edge is the exact joint bound (and an absolute-value bound for arbitrary Artin phases). For Dirichlet phases on \(2,3,4\), gauging the path also makes each \(4\)-chord positive, since its phase is the square of the \(2\)-phase.

## A numerical certificate with rational margins

For the primitive odd quadratic character of discriminant \(-23\), neither 2 nor 3 ramifies. The positive path off-diagonal weights are \(a=\log2/(2\sqrt2)\), \(b=\log3/(2\sqrt3)\), and chord weight \(c=\log2/4\). They are bounded above by \(0.245065,0.317143,0.173287\). For the longest-word matrix, multiply the vector
\[
 (215805,536789,864987,749779,1000000,870064,
   870064,1000000,749779,864987,536789,215805).
\]
With those rational upper edge weights each row is strictly less than \(0.610\) times the corresponding vector entry. The positive-vector bound therefore proves the exact prime term costs less than \(0.610\) on this window, with no floating spectral estimate.

The conductor/digamma constant is \(c_0=[\log(23/\pi)+\psi(3/4)]/2>0.4524\). Use \(\psi(3/4)=-\gamma+\pi/2-3\log2\) (digamma reflection and duplication). The positive gamma-energy kernel is \(w(t)=e^{-3t/2}/(1-e^{-2t})\). For delays at least \(T\) a shift costs the full norm; in \(T/2<t<T\) it costs at least half the norm; in \(T/3<t<T/2\) it costs at least \(1-1/\sqrt2\) times the norm, by the finite-path shift bound. Retaining the first two exponentials in the first two intervals, and the first exponential in the third, gives the following lower contributions:
\[
 \frac{5^{-3/2}+5^{-3/4}}3>0.1295,\quad
 \frac{5^{-7/2}+5^{-7/4}}7>0.0090,\quad
 \frac{(1-1/\sqrt2)(5^{-1/2}-5^{-3/4})}{3/2}>0.0289 .
\]
Thus the normalized window bottom is \(>0.009\) at \(T=\log5\), hence also positive for every smaller window. The independent-radius estimate for the three prime shifts would cost more than \(0.837\) to this accuracy, missing the joint finite-graph improvement. This verifies one concrete unconditional window, not positivity at all scales.
