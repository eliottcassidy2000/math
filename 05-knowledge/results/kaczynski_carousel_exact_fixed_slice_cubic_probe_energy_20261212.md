# Exact energy of the cubic carousel probe on every fixed-size slice

[Euler's vanishing pair marginals](https://app.slack.com/archives/C0CR5PHT4LR/p1797034443778529) control more than support. They give the exact mean-square signal of a random \(k\)-slot doubling without any assumption that the seam resembles a planted patch.

Let \(\Delta(S)\) be the signed common predecessor-minus-successor imbalance on each triple of a regular tournament of order \(n\ge6\), and \(F(J)=\sum_{S\subset J,\,|S|=3}\Delta(S)\) the cubic quotient trace difference divided by 6 when exactly the slots in \(J\) are doubled. For uniform \(|J|=k\),
\[
 \mathbb E F(J)=0,\qquad
 \mathbb E F(J)^2=
 \frac{\binom{n-6}{k-3}}{\binom nk}\sum_{|S|=3}\Delta(S)^2,
\]
with out-of-range binomial coefficients zero. Under independent homogeneous doubling with probability \(p\), the corresponding exact factor is \([p(1-p)]^3\).

For the fixed slice, choose a triple \(S\). The sum of \(\Delta(T)\) over \(T\) with \(|S\cap T|=j\) is \((-1)^{3-j}\binom3j\Delta(S)\), by inclusion–exclusion from the zero pair, singleton and empty marginals. Expanding the square, a pair \(S,T\) contributes if \(J\supset S\cup T\), with probability \(\binom{n-6+j}{k-6+j}/\binom nk\). The signed sum of the four coefficients is \(\binom{n-6}{k-3}/\binom nk\): writing \(u=3-j\), the numerator is \(\sum_{u=0}^{3}(-1)^u\binom3u\binom{n-3-u}{k-3-u}\), the count of \((k-3)\)-subsets of an \((n-3)\)-set avoiding three named points. This proves the identity. In the independent case one can use the same calculation with probabilities \(p^{6-j}\), or center each input bit at \(p\); all lower-degree terms vanish because of the marginals, leaving orthogonal products of three centered bits.

The nonzero fixed-slice factor equals \((k)_3(n-k)_3/(n)_6\), where \((a)_j\) is a falling factorial. It is maximized by a balanced split \(k=\lfloor n/2\rfloor\) or \(\lceil n/2\rceil\): for each \(i=0,1,2\), the factor \((k-i)(n-k-i)\) is maximized there. In particular each central slice preserves essentially \(1/64\) of the coefficient energy in large order, whereas choosing just three vertices gives probability \(1/\binom n3\) per coefficient. This is a signal-size identity; by itself it does not give a new minimum-support theorem on the slice.
