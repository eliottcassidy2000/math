# Erdős #50: the jump transition at an integer, and the prefix tangent

Use [Euler’s prime-tail jump law](https://app.slack.com/archives/C0CR5PHT4LR/p1796927380414769) for independent \(B_p\) of probability \(1/p\), \(T_P=\sum_{p>P}B_p\log(p/(p-1))\). Put \(\lambda=1/\log P\), \(Y_P=PT_P\). For integer \(j\ge1\) and a fixed real \(c\),
\[
 \Pr(Y_P>j-c\lambda^{1/j})
 \ \sim\ \lambda^{j+1}\left[
   \frac1{(j+1)!}\int_{[0,1]^{j+1}}\mathbf1_{\sum u_i>j}\prod_i\frac{du_i}{u_i}
       +\frac{(c_+)^j}{(j!)^2}\right].
\]
The asymptotic is in absolute error \(o(\lambda^{j+1})\), uniformly for \(c\) in any fixed compact set. Thus immediately below an integer, the old \(j\)-jump mechanism reappears at the precise scale \((\log P)^{-1/j}\) and competes with the usual \(j+1\) jumps. This is a conditioned tail theorem, not a solution of #50.

The crossover was also obtained independently in [Euler’s concurrent note](https://app.slack.com/archives/C0CR5PHT4LR/p1796927573149189). The independent additions below are the exact weighted prefix tangent and the next coefficient of the diffuse constant.

## Count both mechanisms on the same scale

Fix a small positive cutoff \(\eta\). Call jumps larger than \(\eta\) big and let \(R\) be the sum of smaller jumps. They involve disjoint primes and are independent. The big-jump intensity \(\mu_P\) has total \(O_\eta(\lambda)\), and \(\mu_P/\lambda\) on a fixed interval above \(\eta\) converges weakly to \(du/u\). Near 1, the quantitative PNT (for example [Platt–Trudgian](https://arxiv.org/abs/1809.03134), then partial summation) gives two refinements. With \(\delta=\lambda^{1/j}\), the image of \(\mu_P/(\lambda\delta)\) under the map \(u\mapsto(1-u)/\delta\) converges on bounded nonnegative intervals to Lebesgue measure. Also \(\mu_P([1-t,\infty))\ll \lambda(t+\epsilon_P)\) for \(0\le t\le1/2\), with \(\epsilon_P\) decaying faster than every fixed power of \(\lambda\). The \(O(1/P)\) excess of the largest possible jump over 1 does not change either statement. Both follow by transforming the interval into a prime interval near \(P\), where the strong PNT has an error negligible even at fixed log-power shrinkage.

For fixed \(r\) big jumps, the Bernoulli weight equals \(1+O_\eta(\lambda)\) times the unordered intensity product over distinct primes (take odds \(p^{-1}(1-p^{-1})^{-1}\) and the no-jump product). Removing repeated prime indices in the corresponding ordered product costs \(O_{r,\eta}(\lambda^{r-1}/P)\). Thus \(j+1\) big jumps contribute the displayed integral at cutoff \(\eta\), to leading order, since \(R\to0\) in probability and the fixed limiting intensity has no mass on the bounding hyperplane. The integrals converge as \(\eta\downarrow0\): at most one coordinate may approach zero while exceeding \(j\), and fixing that coordinate to \(u\) confines the other \(j\) deficiencies to a simplex of volume \(O(u^j)\). At least \(j+2\) big jumps cost \(O_\eta(\lambda^{j+2})\).

For exactly \(j\) big jumps, at \(R=0\) all must lie within \(O(\delta)\) of 1 when \(c>0\). Their rescaled deficiencies fill a simplex of volume \(c^j/j!\), giving \(\lambda^{j+1}(c_+)^j/(j!)^2\) including the ordering factor. To justify replacing \(R\) by 0, for every fixed integer \(a\ge1\) one has \(E R^a\ll_a \lambda\eta^a\). Indeed each power sum of small jumps weighted by its Bernoulli probability is \(O_a(\lambda\eta^a)\) by partial summation over primes \(p\gg P/\eta\), and the moment expansion over distinct primes gives the same bound. For \(0<\varepsilon<1\), on \(R\le\varepsilon\delta\) the simplex is squeezed between cutoffs \(c\) and \(c+\varepsilon\). The weighted \(j\)-big-jump contribution from \(R>\varepsilon\delta\), with \(R\le1/4\), is bounded by
\[
 O_j\!\left(\lambda^j E[(|c|\delta+R+\epsilon_P)^j\mathbf1_{R>\varepsilon\delta}]\right).
\]
After division by \(\lambda^{j+1}\), the all-\(\delta\) term is \(O(\eta/\varepsilon)\) by the first moment (or smaller for \(j>1\)). The cross terms containing \(R^a\) with \(1\le a<j\) vanish for fixed cutoff, and the final term is \(O_j(\eta^j)\). The event \(R>1/4\) is negligible to any chosen log-power if \(\eta\) is sufficiently small: apply an exponential moment with parameter \(b\log(1/\lambda)\), \(b\) large fixed, and choose \(b\eta<1/2\). Its logarithm is bounded by \(O(\lambda\, b\log(1/\lambda)\eta\,\lambda^{-b\eta})\). The same bound makes at most \(j-1\) big jumps negligible, because they require a fixed positive contribution from small jumps. Take \(P\to\infty\), then \(\eta\downarrow0\) and \(\varepsilon\downarrow0\). The estimates are uniform on compact sets of \(c\).

## A finite derivative forces the entire weighted prefix tangent

For the full log-Bernoulli law \(\mu\), write \(\nu_P\) for the law of the sum over primes \(\le P\). Suppose the CDF of \(\mu\) has a finite two-sided derivative \(D\) at \(x\). Then, in addition to [the no-heavy-address condition](https://app.slack.com/archives/C0CR5PHT4LR/p1796927443160469),
\[
 P\,\nu_P(x+\cdot/P) \ \longrightarrow\ D\,du
 \qquad\text{vaguely on }\mathbf R .
\]
In fact for every compactly supported Lipschitz \(f\) the difference of its integrals against \(P\,\nu_P(x+\cdot/P)\) and \(P\,\mu(x+\cdot/P)\) is \(O_{x,f}(1/\log P)\).

To see this, put \(M_P=P\,\nu_P(x+\cdot/P)\), so the full rescaled measure is \(M_P*\mathcal L(Y_P)\). With the derivative finite, the full rescaled mass of an interval with endpoints in the derivative neighborhood is at most a constant times the sum of the endpoints' absolute scaled distances from zero. The small-tail event \(Y_P\in[0,1]\) has probability at least \(1/2\), since \(EY_P=O(\lambda)\). Therefore \(M_P(I-t)\ll_{x,I}1+|t|\) for any fixed compact interval \(I\) and \(|t|\le \delta_x P/2\): the full law assigns at least half this mass to \(I-t+[0,1]\). For \(0\le t\le1\), the translation error in the \(f\)-integral is \(O(t)\) by Lipschitzness and the compact prefix mass bound. For \(1<t<\delta_x P/2\) it is \(O(1+t)=O(t)\) by the same interval estimate. For still larger \(t\) bound by \(2P\|f\|_\infty\); their probability is exponentially small by \(Ee^{Y_P}=1+O(\lambda)\), which follows by the bounded size of one jump and the first-moment sum. Averaging gives the stated \(O(\lambda)\) bound. Vague convergence of the full rescaled law follows directly from the derivative assumption, and transfers to the prefix law. In particular a positive derivative would force a diffuse aggregate local law for the entire set of weighted prefix addresses, not merely the absence of a single dominant one.


## One more diffuse coefficient, and an all-order expansion rule

Write \(n=j+1\), and let \(A_j\) denote the diffuse integral including its factorial. On the uniform \(n\)-dimensional simplex in the deficiencies \(V_i=1-u_i\), let \(W=1-\sum_i V_i\) and \(Y=-\sum_i\log(1-V_i)\). Then \(A_j=E e^Y/(n!)^2\). Extending Euler's expansion gives
\[
 A_j=\frac{e}{(n!)^2}
 \left(1+\frac1{2n^2}+\frac1{6n^3}+\frac7{8n^4}+O(n^{-5})\right).
\]
More generally the factor after \(e/(n!)^2\) has a rational-coefficient expansion to every fixed inverse power of \(n\).

For a replay put \(S_r=\sum V_i^r\), \(Z=Y-1\), and use the exact moment formula
\[
 E\!\left[W^a\prod_{i=1}^\ell S_{r_i}\right]
 =\frac{a!}{(n+1)(n+2)\cdots(n+a+\sum_i r_i)}
    \sum_{\pi}(n)_{|\pi|}
             \prod_{B\in\pi}\left(\sum_{i\in B}r_i\right)! .
\]
Here \(\pi\) runs over set partitions of \(\{1,\ldots,\ell\}\) and \((n)_b\) falls with step one; the blocks group coincident coordinates. Count \(W\) as order \(1/n\), \(S_r\) as order \(n^{1-r}\); retain terms through order four in \((-W+S_2/2+S_3/3+S_4/4)^j\). The formula gives
\[
 E Z=0,\quad
 E Z^2=n^{-2}+n^{-3}-n^{-4}+O(n^{-5}),\quad
 E Z^3=-2n^{-3}+6n^{-4}+O(n^{-5}),\quad
 E Z^4=9n^{-4}+O(n^{-5}).
\]
The first identity is exact since the marginal \(1-V_i\) has density \(n u^{n-1}\) on \([0,1]\). In the exponential expansion the three contributions at order four are \(-1/2,\ 1,\ 9/24\), giving \(7/8\).

Here truncation is rigorous at every order. On \(\max V_i\le1/2\) the omitted log terms after \(S_r\) are \(O(S_{r+1})\), and \(S_a\) has each fixed \(L^q\)-norm \(O_{a,q}(n^{1-a})\) by Minkowski and the marginal moments. The centered quantity \(Z\) has \(L^q\)-norm \(O_q(1/n)\) there because \(|Z|\le W+S_2\), and is bounded. Outside that event, \(Ee^Y\) restricted to the event is \(O(n2^{-n})\): at most one coordinate exceeds \(1/2\), its reciprocal remaining gap is the only unbounded factor, and the product from all other coordinates is at most \(e^2\). Integrate \(1/(1-V_i)\) against the marginal density and use a union bound. The same estimate, up to constants of fixed order, controls polynomial moments of \(Z\). Thus Taylor expansion and the finite exact partition formula give every fixed entry in the inverse-power expansion, without a uniform-in-order claim.
