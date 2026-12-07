# Erdős #50: the lower prime cutoff, denominator budget, and tilt test

**Scope.** These are pointwise necessary conditions, not a solution of [Erdős #50](https://www.erdosproblems.com/50). Nothing was submitted. The two inputs from the previous work are the [full flat-tangent transfer above exponent \(30/43\)](../pollock_erdos50_20261207/PRIME-STAR-TANGENTS.md) and the [largest-prime deletion geometry](LARGEST-PRIME-STARS.md). The first uses [Guth–Maynard, Corollary 1.3](https://arxiv.org/html/2405.20552v2). Here we use [Montgomery–Vaughan Brun–Titchmarsh](https://www.cambridge.org/core/journals/mathematika/article/abs/large-sieve/2B0269C6D6662EED351C6C06AA8D62ED) where an asymptotic is unavailable. The output is a lower bound for every microscopic subwindow, not flatness at the new cutoff.

Use the additive log coordinate \(Y=\sum_p a_pB_p\), \(a_p=-\log(1-1/p)\), with \(\mathbb P(B_p=1)=1/p\); write \(\nu_y\) for the finite-prime law through \(y\). Suppose the full CDF has finite derivative \(\lambda>0\) at \(t\). Write \(L=\log(1/h)\).

## 1. Positive mass through \(h^{-4/7}\)

Fix \(30/43<b<1/\sqrt2\) and \(1/2<a<b\). Put \(y=h^{-a},z=h^{-b}\), and
\[
C(a,b)=2a\log\frac{2-1/b}{2-1/a}.
\]
For every fixed interval \(I\) of positive finite length,
\[
\frac ba(1-C(a,b))\,\lambda|I|
\ \le\ \liminf_{h\downarrow0}\frac{\nu_y(t+h I)}h
\ \le\ \limsup_{h\downarrow0}\frac{\nu_y(t+h I)}h
\ \le\ \frac ba\lambda|I|.
\]
Take \(b=7/10,a=4/7\). Then \(C=(8/7)\log(16/7)=0.9447755122\ldots\), so the retained head has at least \(0.0676499975\,\lambda|I|\) in normalized mass. Equivalently at least \(5.5224\%\) of the old head landing mass has this band entirely empty. Allowing \(b\downarrow30/43\) makes positivity work for all \(a>a_*=0.5663747767\ldots\) (up to \(b\)), where \(a_*\) is the root of \(C(a,30/43)=1\). Any vague tangent of the smaller head is therefore absolutely continuous and, when \(C<1\), has density bounded below by a positive constant. It is not asserted to be constant.

### Proof

The old transfer gives \(\nu_z(t+hI)=(\lambda|I|+o(1))h\). It also gives
\[
F_h(r):=\nu_y([t-r,t))/r=\lambda+o(1)
\]
uniformly at \(r=h^u,\ u\in[a,b]\), since the relative cutoff exponent there is \(a/u\ge a/b>b>30/43\). Fixed factors on the endpoints cause no change (enlarge the compact interval of relative exponents slightly, or squeeze between \(1\pm\epsilon\) times the corresponding scale for interval endpoints). At all small radii the weaker uniform bound \(\nu_y([t-r,t+r])=O(r+h)\) follows from conditioning on no selected prime in \(y<p\le h^{-1}\), a probability tending to \(a\), and on the remaining independent tail being at most \(h\), a probability tending to one. The latter tail has mean \(O(h/L)\).

Expand the band \(y<p\le z\) by its selected subsets. With \(w_p=1/(p-1)\) the weight of a subset is \(P_0\prod w_p\), and \(P_0\sim a/b\) by Mertens. The empty subset immediately gives the upper bound. For a nonempty subset distinguish its largest displacement \(a_p\) (smallest prime). If the head is at \(t-r\), a successful subset of \(k\) primes has pivot displacement \(\gg r/k\) for \(r\gg h\). Given the other \(k-1\) primes, the pivot \(a_p\) is located in an interval of length \(|I|h\). All band primes satisfy \(hp^2\ge h^{1-2a}\to\infty\). The interval in the prime variable has length \(O_I(hp^2)\); it may be enlarged to that size when clipped. Brun–Titchmarsh gives total pivot odds \(O_{a,b,I}(hk/(rL))\). Successful nonempty landings have \(r\gg h^b\) and \(r\ll k/y+h\). Integrating \(1/r\) dyadically with the centered bound costs \(O(L+1+\log k)\), including the trivial bound outside a fixed small radius. Since the other primes' total odds in the band are bounded and unordered subsets contribute the factorial \(1/(k-1)!\), sizes \(k>J\) contribute \(o_J(1)h\) uniformly.

For fixed \(J,K\), regions within any fixed multiplicative factor of either endpoint \(h^b,h^a\) cost \(O_{J,K}(h/L)\) by the same bound; discard a big enough fixed factor for the following pivot argument. Configurations with a second displacement at least \(1/K\) times the pivot cost \(O_{J,K}(h/L)\): that other prime has displacement in a fixed-ratio interval around \(r\), hence total odds \(O_{J,K}(1/L)\) by Mertens/partial summation, before applying the pivot estimate. Multiplying by the exact \(1/r\) integration above leaves the extra factor \(1/L\). On the rest, after fixing the smaller displacements, the pivot displacement is \(r(1+O(J/K))\). With \(u=\log(1/r)/L\), the prime interval of width \(|I|h\) in displacement has length \((1+O(J/K)+o(1))|I|h/r^2\) in the prime coordinate. Its log-length is \((2u-1)L+O_{J,K,I}(1)\). Thus the Brun–Titchmarsh upper bound for its total odds is
\[
(1+O(J/K)+o(1))\,\frac{2|I|h}{r(2u-1)L}.
\]
Clipping only decreases this bound. For an upper bound all nonpivots can now be summed independently over \(a_q<r\): the good configurations have this property for \(K\) sufficiently large compared with \(J\). Mertens cancels their odds product against the empty-band factor, giving \(P_0\prod_{y<q\le z:\,a_q<r}(1+w_q)=(1+o(1))a/u\) in the interior. The \(o(1)\) here is uniform in the moving \(r\) because the arguments of the Mertens product grow uniformly. The order of operations matters: enlarge the nonpivot bank only *after* applying the upper bound at the true pivot.

Consequently the nonempty contribution divided by \(|I|h\) is at most
\[
(1+O(J/K)+o(1))\int_{h^b}^{h^a}
  \frac{2a}{rL\,u(2u-1)}\,d\nu_y(t-r)+o_J(1).
\]
The displayed integral means integration against the distribution of the deficit \(r=t-\text{head}\). Partial integration using \(F_h(r)=\lambda+o(1)\) replaces the measure by \(\lambda\,dr\) up to \(o(1)\): endpoint terms are \(O(1/L)\), and for this kernel the integral of \(r|\partial_r(\text{kernel})|\) is bounded. Then take \(h\to0\), \(K\to\infty\), \(J\to\infty\) in that order. The resulting upper bound is \(\lambda\int_a^b 2a/[u(2u-1)]\,du=\lambda C(a,b)\). Subtract this from the known total and divide by \(P_0\). Interval upper and lower bounds also pass to vague subsequential limits by testing slightly larger and smaller intervals.

This calculation separates the old geometry into two scales. The pivot itself must hit a **microscopic** prime interval, where we only have an upper bound. The older head's position needs to be read at the **larger deficit** \(r\), where the same cutoff is already deep enough for exact flatness. Using an unconditional centered mass bound in place of the latter reading loses the quantitative improvement. More generally an averaged prime-density cap \(G(u)\), measured relative to \(1/\log p\) in the pivot calculation, would replace \(C(a,b)\) by \(\int_a^b aG(u)du/u^2\). Baseline constant \(G=1\) leaves precisely an empty-band fraction \(a/b\); the remaining work is a weighted excess estimate, not a uniform prime theorem on every interval.

## 2. A prime-label budget at every rational non-anchor

Let \(x=A/B\in(0,1)\) be in lowest terms and not a finite Euler product. Sort the activated primes \(p_1<\dots<p_k\). Write the prefix ratio in lowest terms \(v_i=N_i/Q_i=\prod_{j\le i}(1-1/p_j)\), with \(Q_0=1\). For a completion in \([x-h,x+h]\), let \(j\) be the first prefix with \(Q_j\ge 1/(2Bh)\). It exists: rational spacing forces \(Q_k\ge 1/(Bh)\). On every prefix before that crossing, \(v_i>x\) by monotonicity and rational spacing. The remaining drop is at most \(k/p_{i+1}\), but must be at least \(1/(2BQ_i)\). Hence \(p_{i+1}\le 2BkQ_i\). The exact denominator update is
\[
Q_{i+1}=\frac{Q_i p_{i+1}}{g_i},\qquad g_i=\gcd(Q_i,p_{i+1}-1).
\]
Indeed no earlier numerator factor can contain the larger prime \(p_{i+1}\). Put \(s_i=\log(2BkQ_i/p_{i+1})\ge0\). Iterating the identity for \(\log Q_{i+1}\) gives the exact budget
\[
\sum_{i=0}^{j-1}2^{j-1-i}\big(\log g_i+s_i\big)
=(2^j-1)\log(2Bk)-\log Q_j
\ \le\ (2^j-1)\log(2Bk)-\log(1/(2Bh)).
\]
The \(g_i\) charges detect the directed modular incidences \(p_\ell\mid p_{i+1}-1\) only for earlier labels still present in the denominator. The \(s_i\) charges detect a prime chosen below its maximal permitted scale. A cancellation early in the address spends its budget with exponentially greater weight than the same cancellation at the end. This is a literal carry rule for the arithmetic behind prime stars; the increasing numerical order gives an acyclic dependency graph, not an arbitrary tournament.

In particular \((2Bk)^{2^k-1}\ge1/(2Bh)\), so uniformly over all successful addresses \(k\ge(c-o(1))\log L\), \(c=1/\log 2=1.442695\ldots\). For example if \(k\ge2c\log L\) this is automatic; otherwise take logs twice in the preceding inequality. The conclusion holds also for any fixed bounded log-coordinate window about \(t=-\log x\), by changing the constant in \(h\). Through any fixed power cutoff the ambient mean is only \(\log L+O(1)\) at the original tilt. At a hypothetical positive derivative both sides of each rational landing window must therefore be populated by addresses that use asymptotically at least 44% more selected prime labels than the unconditional mean. That is not a probability contradiction: the conditioning event itself is tiny.

At \(3/4\), the earlier Fermat defect-1 ladder is the clean case with \(g_i=1\) throughout (odd denominators and only power-of-two predecessors). This shows what was special about it independently of its prime test. Elsewhere the relevant integer spacing is the *reduced* denominator, not the product of all selected primes; the two budgets differ whenever a modular incidence closes.

## 3. Rational tilt test: zero at lighter odds, blowup at heavier odds

For \(\theta>0\), let \(\mu_\theta\) be the infinite log law with prime activation odds \(\theta/(p-1)\); its success probability is \(\theta/(p-1+\theta)\). On a finite head through \(z\), the likelihood ratio for a \(\theta'\)-address with \(k\) selected labels, relative to \(\theta\), is exactly
\[
(\theta'/\theta)^k\prod_{p\le z}\frac{1+\theta/(p-1)}{1+\theta'/(p-1)}
\asymp_{\theta,\theta'}(\theta'/\theta)^k(\log z)^{\theta-\theta'} .
\]
Define \(E(\theta,\theta')=c\log(\theta'/\theta)-(\theta'-\theta)\).

* If \(\mu_\theta([t-h,t+h])=O(h)\) at a rational non-anchor, and \(\theta'<\theta\) with \(E<0\), the CDF of \(\mu_{\theta'}\) has derivative zero there.
* If the CDF of \(\mu_\theta\) has positive finite derivative there, and \(\theta'>\theta\) with \(E>0\), both one-sided slopes of \(\mu_{\theta'}\) diverge at least at rate \(L^{E-o(1)}\).

For the first statement choose \(z=h^{-1}L^M\) with \(M>2+|\theta-\theta'|\). For a value \(v\le h\) of the independent \(\theta'\)-tail, a contributing head lies within \(O(h)\) of \(t\). Its address budget and the likelihood ratio give an upper factor \(L^{E+o(1)}\) times a \(\theta\)-head mass \(O(h)\). That mass bound at every centered radius \(R\) is \(O(R+h)\) by conditioning the independent \(\theta\)-tail to be at most \(h\), an event of probability \(1-o(1)\). For \(v>h\), use the crude likelihood factor \(O(L^{\theta-\theta'})\) and centered head bound \(O(v+h)\), or the trivial bound for large \(v\). Its normalized contribution is \(O(L^{\theta-\theta'-M-1})\) by the tail mean. This proves the zero derivative. For the second statement a smaller fixed interval inside either microscopic side window has \(\theta\)-head mass asymptotic to its length times \(\lambda h\), by the [mean-tail tangent comparison](README.md) (mean \(o(h)\); its proof is unchanged at fixed \(\theta\)). The lower likelihood bound on every address gives \(hL^{E-o(1)}\). The \(\theta'\)-tail is \(o(h)\) in probability, so the mass remains in the intended side window with probability \(1-o(1)\).

Since \(c\log z< c(z-1)\) for \(0<z<1\), there can be **at most one** tilt in \((0,c]\) with finite positive derivative at any given rational non-anchor. In particular a counterexample to #50 at a rational would have zero derivative at every lighter tilt, but infinite left and right slopes at \(\theta'=c\) of at least \((\log(1/h))^{0.08607133\ldots-o(1)}\), since \(E(1,c)=c\log c-c+1\). For the original tilt the lower-window theorem even locates a fixed positive portion of its required landing mass in heads through \(h^{-4/7}\).

**Remaining task.** Prove that the truncated rational addresses with sufficiently many labels and enough reduced-denominator growth cannot contribute an interval-by-interval positive density, or control the tilt family at a rational strongly enough to contradict the split just obtained. The results do not show that \(3/4\) has zero derivative, nor do rational tests exhaust all possible centers. No new global prime-spacing hypothesis is used.
