# Wide trims subtract \(e\log e\) from the upper-wheel ledger

The [prime-restricted joint limit](https://github.com/eliottcassidy2000/math/commit/6196bc1b92954dfadfeebba6785b0de492aa2f05) controls polylogarithmic trims by averaging primes. There is a separate **pointwise** range: for every prime \(p\in[X,2X]\) and integer \(1\le e\le X/20\) in the upper selector parametrization \(r=(p-\delta)/3+e\), the number of bad folded displacements satisfies
\[
 B_e(r)=e\log(X/e)+O(e+\sqrt X).
\]
In particular for \(\sqrt X\le e\le X^{1-\varepsilon}\), the relative error tends to zero uniformly, without averaging over primes. This is a local wheel count, not consecutive-prime realization.

**Small-displacement correction.** The [exact divisor ledger](https://github.com/eliottcassidy2000/math/commit/7d9a065871729e6a1bbc0d1252147370ab5c250d) sums \(\tau((r-s)/2)\) over the allowed parity \(s\in[0,2e]\). For each \(t\le2e\), the divisor ledger counts the number of \(s\in[0,2e]\) with \(s\equiv r\bmod 2t\), namely \(e/t+O(1)\), with absolute error uniform in \(r\). The actual wheel counts at most one bad displacement at each such \(t\), regardless of the odd-quotient rule. Summing and adding zero shows the signed correction is
\[
 c_e(r)=-e\sum_{t=1}^{2e}1/t+O(e)=-e\log e+O(e)
\]
uniformly in \(r>2e\). No prime distribution enters.

**Wide divisor window.** The divisor arguments are \(e+O(1)\) consecutive integers of size comparable to \(X\), because \(e\le X/20\) and \(p\in[X,2X]\). The divisor hyperbola and harmonic sum give \(\sum_{n\le Y}\tau(n)=Y\log Y+(2\gamma-1)Y+O(\sqrt Y)\); it follows by differencing endpoints that the window sum is \(e\log X+O(e+\sqrt X)\). Combining with the negative correction proves the law. Thus retaining the names of small displacements is essential at polynomial trim: for \(e=X^\alpha\), \(1/2\le\alpha<1\), the leading factor is \(1-\alpha\) relative to \(e\log X\). The intermediate range between the polylogarithmic average and the square-root pointwise theorem is not covered by this argument.
