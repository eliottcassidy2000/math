# Exact Rényi pressure and small-support exponent for Pollock words

The [seven-symbol Pollock word law](pollock_vertical_word_total_variation_information_windows_20261210.md) has the same Shannon entropy rate in both twists, but it does not have the same Rényi rates. Here is the complete nonnegative-order formula, and the exact exponent for how much model mass can be captured by an exponentially small word bank. These are statements about the Frobenius model. The support exponent yields a quantitative lower bound on the arithmetic total-variation error; it does not locate the arithmetic transition or address integer representability.

Use natural logarithms. Write \(\varepsilon=\chi(-3)=\pm1\), let \(P_{\varepsilon,L}\) denote the length-\(L\) word law, and put
\[
 h_q=3^{-q}+(2/3)^q,\qquad
 \lambda_+(h)=\frac{h^2+h+\sqrt{(h^2-h)^2+4h}}2,\qquad
 \lambda_-(h)=\frac{h+1+\sqrt{(h-1)^2+4h^2}}2 .
\]
Then for every finite \(q\ge0\) the pressure is
\[
 {\cal P}_\varepsilon(q):=\lim_{L\to\infty}\frac1L
           \log\sum_w P_{\varepsilon,L}(w)^q
             =\log\lambda_\varepsilon(h_q)-q\log2.        \tag{1}
\]
At \(q=0\) the sum counts positive-probability words. The Rényi rate is \({\cal P}(q)/(1-q)\) for \(q\ne1\). It is **strictly larger in the positive twist at every \(q\ne1\)**, including \(q=0\) and the min-entropy limit. At \(q=1\) the rates agree, \(\log2+H_{\rm bin}(1/3)\).

## 1. Only two parity chains are needed

Use the actual first-cubic signs \(s_i\), \(1\le i\le L\), with the two boundary signs \(s_0,s_{L+1}\). They are iid fair signs in the resolved Frobenius model. The second cubic's sign at site \(i\) is \(\varepsilon s_{i-1}s_{i+1}\): the short-edge product over \(i-1,i,i+1\) is the long discriminant sign, with the same square class on the leading constants. Conditional on signs, each positive cubic independently chooses identity with probability \(1/3\) or 3-cycle with \(2/3\). A negative cubic is forced to be a transposition. For a resolved history of \(M\) positive cubics, summing the conditional \(q\)-powers over the class choices thus gives \(h_q^M\).

The four-state decoder bounds the number of resolved histories per observed word by four in either twist. For any \(q\ge0\), grouping their probabilities and taking the \(q\)-power changes the partition sum by a factor between \(4^{-|q-1|}\) and \(4^{|q-1|}\), by the finite power-mean inequality (or direct counting at \(q=0\)). In particular it does not affect (1). On resolved histories it remains to sum \(h^M\) over the signs with the prefactor \(2^{-q(L+2)}\).

The sign interactions join sites of equal parity at distance two, so this sum factors into two ordinary nearest-neighbor chains. Each interior site with sign \(+\) gives a factor \(h\); an edge from \(s\) to \(t\) gives \(h\) if \(\varepsilon st=+\). The two exterior boundary sites have no site weight. In the sign order \(+,-\), the bulk transfer matrices (assign the site weight to the arriving site) are
\[
  B_+(h)=\begin{pmatrix}h^2&1\\h&h\end{pmatrix},\qquad
  B_-(h)=\begin{pmatrix}h&h\\h^2&1\end{pmatrix}.
\]
At each fixed \(q\) they are strictly positive, and the two chains together have \(L\) edges. Their boundary vectors only change the constant factor. Their Perron eigenvalues are precisely \(\lambda_\pm(h)\), proving (1). Thus the finite-support exponents for the number of words are \(\log(3+\sqrt3)\) and \(\log((3+\sqrt{17})/2)\) respectively. The min-entropy rates are \(\log2+\tfrac12\log(3/2)\) and \(\log2\): \(h_q\sim(2/3)^q\), \(\lambda_+(h)\sim\sqrt h\), and \(\lambda_-(h)\to1\) as \(h\downarrow0\). Grouping changes maximum probability by at most a factor of four, so the same statement applies to observed words.

The characteristic polynomials \(p_\pm(x)\) both satisfy \(p_\pm(2h)=-h(h-1)^2\) and have difference \((h^2-1)(x-2h)\). For \(h\ne1\), \(2h\) lies strictly between both pairs of roots. Evaluate \(p_+\) at the larger root \(\lambda_-\): its sign is negative for \(h>1\) and positive for \(h<1\), proving \(\lambda_+>\lambda_-\) for \(h>1\) and the reverse for \(h<1\). Since \(h_q>1\) exactly for \(q<1\), division by \(1-q\) gives the asserted strict Rényi comparison in both cases. The Shannon identity follows from the fair-sign expectation \(EM=L\), or by differentiation at one.

## 2. Exact exponent for the best undersized model support

For a size rate \(R\ge0\), let \(\mathcal M_{\varepsilon,L}(R)\) be the maximum model probability of any at most \(\lfloor e^{LR}\rfloor\) words. Put \(H=\log2+H_{\rm bin}(1/3)\). For \(0\le R<H\),
\[
 \lim_{L\to\infty}-\frac1L\log\mathcal M_{\varepsilon,L}(R)
      =E_\varepsilon(R)
      :=\sup_{q>1}\frac{-{\cal P}_\varepsilon(q)-(q-1)R}{q}.        \tag{2}
\]
This gives an exponential refinement of the support obstruction above the logarithmic information threshold. In particular \(E_+(R)>E_-(R)\) for every \(0\le R<H\). The positive twist is strictly harder to approximate by an undersized word support even though the two Shannon rates agree. For actual arithmetic length-\(L\) words with \(\log p/L\to R\in(0,H)\), support on at most \(p\) words alone gives
\[
                   d_{\rm TV}\ge1-\exp[-L(E_\varepsilon(R)+o(1))].
\]
This is a lower bound on arithmetic TV, not equality.

Hölder gives the upper bound on captured mass in (2). For sharpness, write \(I_q=-{\cal P}'(q)\) and \(R_q={\cal P}(q)+q I_q\). Under the tilted **observed-word** law proportional to \(P(w)^q\), the information \(-L^{-1}\log P(w)\) concentrates at \(I_q\). Indeed Chernoff bounds at \(q\pm t>0\) and differentiability of (1) give exponentially small probability of any fixed deviation. A tilted typical set of information width \(\delta\) has at most \(\exp(L(R_q+q\delta+o(1)))\) words: each has tilted mass at least its reciprocal. Its original mass is at least \(\exp(L(R_q-I_q-(q-1)\delta+o(1)))\).

For completeness, \({\cal P}''(q)>0\) at every finite \(q>0\). In the resolved law tilted by the \(q\)-power, given the signs the positive-cubic identities are iid Bernoulli with parameter \(3^{-q}/h_q\); the conditional variance of log probability is \(M\) times a strictly positive constant. The tilted mean of \(M/L\) tends to \(h_q\lambda'(h_q)/\lambda(h_q)>0\) by the positive transfer matrices and their entrywise nonnegative, nonzero derivatives. The resolved pressure and its finite derivatives converge locally using the simple positive eigenvalue and the strictly smaller second eigenvalue; hence the lower variance bound proves strict convexity of (1). It follows \(R_q\) decreases continuously from \(H\) at \(q=1\) to zero as \(q\to\infty\), the latter from the explicit eigenvalue asymptotics (their errors, and differentiated errors, are exponentially small in \(q\)). The derivative of the objective in (2) has sign \(R_q-R\). For \(0<R<H\), take \(q\) with \(R_q<R\) and then approach the unique optimizer, letting \(\delta\) tend to zero within the rate constraint. The typical-set construction attains (2). The case \(R=0\) is the previously computed maximal-probability rate. At every finite optimizer of the negative-twist exponent, its objective is strictly raised by switching to positive twist, proving the comparison.

The [exact replay](../../04-computation/experiments/pollock_renyi_twist_pressure_20261210/replay.js) checks 104 small partition functions against direct sign enumeration. It also checks that the minimum \(M\) in negative twist is zero and in positive twist is \(\lfloor L/4\rfloor+\lfloor(L+1)/4\rfloor\): in each parity chain every disjoint pair of consecutive weighted sites costs at least one, and alternating signs with free exterior endpoints attains the bound. The [entropy-addressed Fermat switches](https://github.com/eliottcassidy2000/math/commit/47ce6d559b7e0cefa7893e2d1ccdcd12dc813c14) prompted keeping the information rate distinct from the support count; the [signed Collatz census](https://github.com/eliottcassidy2000/math/commit/91192fe9184a0e823d69bb26ebaa7f6163c00b33) suggested a sign transfer rather than an alphabet transfer; [S248's oscillator representation](../../00-navigation/S248.md) suggested splitting into invariant parity chains before diagonalizing.
