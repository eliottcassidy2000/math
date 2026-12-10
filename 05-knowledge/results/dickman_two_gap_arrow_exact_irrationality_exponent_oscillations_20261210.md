# Two-gap time-arrow errors read the full irrationality exponent

2026-12-10. Refines the [Pell-type arrow obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796894890894859) and [algebraic many-view clocks](dickman_many_view_algebraic_clocks_arrow_hierarchy_20261210.md). The badly approximable case has one sharp power; a Liouville clock crosses between two different powers.

Take three exact observations of the stationary unit-jump Dickman path, at gaps \(d,\alpha d\) for fixed irrational \(\alpha>0\), and let \(e_\alpha(d)\) be the equal-prior optimal probability of guessing the wrong arrow. Write \(\mu(\alpha)\in[2,\infty]\) for the ordinary rational irrationality exponent. Then
\[
\begin{split}
 \liminf_{d\downarrow0}\frac{\log\log(1/e_\alpha(d))}{\log(1/d)}
 &=1+1/\mu(\alpha),\\
 \limsup_{d\downarrow0}\frac{\log\log(1/e_\alpha(d))}{\log(1/d)}
 &=2-1/\mu(\alpha).
\end{split}
\]
In particular almost every clock ratio has double-log exponent \(3/2\) (not necessarily bounded constants at that power). A Liouville clock has liminf 1 and limsup 2. One source of such ratios is a typical totient value \(e^{-S}\) itself: [its canonical continued-fraction records](erdos50_canonical_denominator_erasure_cutoff_and_continued_fraction_records_20261210.md) have unbounded irrationality exponents. This is an oscillation between scales on one fixed clock, not a comparison of different clocks.

## Exact denominator budget up to tolerance constants

Let \(D_\alpha(\eta)=\min\{q\ge1:\exists\,p\in\mathbb Z,\ |\alpha-p/q|\le\eta\}\). The jump geometry and the interior construction give, for some fixed positive \(c,C\) depending on the clock and tilt,
\[
 c\,\frac{D_\alpha(Cd)}d\log\!\left(\frac{D_\alpha(Cd)}d\right)
 \le -\log e_\alpha(d)
 \le C\,\frac{D_\alpha(cd)}d\log\!\left(\frac{D_\alpha(cd)}d\right).
\]
For the first inequality, exclude the no-jump sheets, which are singular in the competing direction. If the total numbers of jumps of the two explanations on the two respective edges are \(n_0,n_1\), common support requires \(|n_1/n_0-\alpha|\ll d\) and every height \(\asymp n_0/d\). This follows from \((1-e^{-h})(x_{\rm left}+x_{\rm right})\in[e^{-h}n,n]\) and the fact that both directions can occur only when the heights agree to relative \(O(d)\). Hence \(n_0\ge D_\alpha(Cd)\), and the stationary upper tail costs \(\exp(-c x\log x)\) at that height.

For the other inequality choose \(q=D_\alpha(cd)\) and its accompanying integer \(p\), and take constant central height \((q/2)\coth(d/2)\), asking for \(q\) jumps in both directions on the first edge and \(p\) on the second. The midpoint matching count for the second edge is \(\alpha q+O(d^2q)\); the approximation puts it in the interior of its \(O(dq)\)-wide allowance, taking \(c\) sufficiently small. The same is true on a small product interval of heights. The stationary and transition density lower bounds as in the algebraic clock proof yield overlap of mass at least \(\exp[-C(q/d)\log(q/d)]\). This establishes both estimates without any uniform Diophantine hypothesis.

Since \(1\le D_\alpha(\eta)\ll1/\eta\), the logarithm factor has no effect on the double-log powers. Multiplying \(\eta\) by any fixed constant also does not change the liminf and limsup of \(\log D_\alpha(\eta)/\log(1/\eta)\). It remains to compute those two numbers.

## Continued-fraction envelope

The definition of the irrationality exponent gives
\[
 \liminf_{\eta\to0}\frac{\log D_\alpha(\eta)}{\log(1/\eta)}=\frac1{\mu(\alpha)}.
\]
For the upper endpoint take successive continued-fraction convergents \(p_n/q_n\), with errors \(\eta_n=|\alpha-p_n/q_n|\). They decrease and satisfy \(\eta_n\asymp1/(q_nq_{n+1})\). For \(\eta_{n+1}\le\eta<\eta_n\), \(D_\alpha(\eta)\le q_{n+1}\). In the other direction at \(\eta=\eta_n/2\), any qualifying rational differs from \(p_n/q_n\), so rational spacing forces
\[
 1/(q q_n)\le |\alpha-p/q|+\eta_n\le3\eta_n/2;
\]
hence \(D_\alpha(\eta_n/2)\gg q_{n+1}\). The upper endpoint is therefore
\[
 \limsup_n\frac{\log q_{n+1}}{\log q_n+\log q_{n+1}}
   =1-\frac1{\mu(\alpha)}.
\]
The last equality uses \(\mu(\alpha)=1+\limsup_n\log q_{n+1}/\log q_n\), from the convergent errors and Legendre's criterion (all sufficiently good approximants beyond exponent two must be convergents). Adding the common factor \(1/d\) to both costs gives the theorem. For almost every irrational \(\mu=2\) by the elementary summable interval bound at every exponent \(2+\varepsilon\) and Dirichlet's lower bound. The conclusion thus distinguishes a rigid badly approximable clock, a typical real clock, and a totient-generated Liouville clock without changing the observed stationary process.

## Totient clocks: large jumps between cutoffs a constant factor apart

There is a more local crossover at any convergent \(p/q\) with next denominator \(q'\) and \(q'/q\to\infty\). Write \(\eta=|\alpha-p/q|\). With \(c,C\) the fixed denominator-budget constants, set \(d_+=2\eta/c\) and \(d_-=\eta/(2C)\); these differ by a **fixed factor**. At \(\eta\) times any fixed positive constant, a rational different from \(p/q\) in the window has denominator \(\gg q'\) by spacing. Hence \(D_\alpha(c d_+)\) and \(D_\alpha(Cd_+)\) both equal \(q\) eventually (enlarge \(C\) so \(C\ge c\)). At the lower cutoff \(D_\alpha(Cd_-)\gg q'\); the next convergent itself gives \(D_\alpha(cd_-)\le q'\) eventually because its error divided by \(\eta\) is \(O(q/q')\). Therefore
\[
 -\log e_\alpha(d_+)\asymp (q/\eta)\log(q/\eta),\qquad
 -\log e_\alpha(d_-)\asymp (q'/\eta)\log(q'/\eta).
\]
Since \(\eta\asymp1/(qq')\), the ratio of the two logarithmic factors is bounded between fixed positive constants, and
\[
 \frac{\log\!\bigl(\log(1/e_\alpha(d_-))/\log(1/e_\alpha(d_+))\bigr)}{\log q}
 =\frac{\log(1/\eta)}{\log q}-2+O_\alpha(1/\log q).
\]
For a totient-generated \(\alpha\), use its extreme canonical convergents. On those records the right-hand side is the canonical record size up to a relative \(1+o(1)\), by the rigorous reduced-denominator comparison. At \(N^{1/\theta}\) normalization this inherits the same marked Poisson extreme process and Fréchet maximum. In this application the randomness comes from the totient ratio used as the fixed clock; the Bayes error is the deterministic error function for that clock. A constant-factor change of observation scale thus recovers the large continued-fraction jump, not just the two global envelope exponents.
